#include "../TPCPadHelper.hh"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TDatime.h>
#include <TError.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TPaveText.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TChain.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TTree.h>

using namespace std;

// Pad-by-pad TPC Y offset from DstTPCHelixCalibration output.
// For each pad, the peak of the exclusive residual Y (hit - fit), filled
// from the tree (residual_ex_y), is taken as the offset dY and
// folded into the TPC Y parameter y = (ct - p0)*p1 as
//   p0_new = p0 + dY / p1
// Pads with fewer than min_entries entries take the mean offset of the
// neighboring pads in the same layer (fill_empty), or keep their parameter.
// Cuts: exclusive fit done, not accidental, track chisqr < max_chisqr.
// Beam tracks whose inclusive radius is below LowLimitBeam (r < 2000 mm,
// about 0.6 GeV/c) are skipped, and hits whose exclusive fit stuck at that
// limit (r_ex = 2000 mm) are skipped: their exclusive residuals are not valid.
// size1_only: use only hits whose cluster has one pad (track_cluster_size == 1),
// so that the residual is the offset of that pad alone (no mixing with neighbors).
// Outputs then get the suffix "_size1".

const int min_entries = 100;
const double max_chisqr = 10.;
const double r_limit_beam = 2000.; // LowLimitBeam[kHelixR] in TPCLocalTrackHelix.cc

vector<int> runnumbers = {2599, 2601, 2602, 2603, 2604, 2606, 2607};

// set the runs from a comma separated list, e.g. set_runs("2599,2601") before the main call
void set_runs(const char* list)
{
  runnumbers.clear();
  TObjArray* a = TString(list).Tokenize(",");
  for(int i = 0; i < a->GetEntries(); i++)
    runnumbers.push_back(((TObjString*)a->At(i))->GetString().Atoi());
  delete a;
}

// "run02599_02601" for the output names, "run02599, run02601" for the title
string run_label(const char* sep_first, const char* sep)
{
  string label;
  for(size_t i = 0; i < runnumbers.size(); i++)
    label += Form("%s%05d", i == 0 ? sep_first : sep, runnumbers[i]);
  return label;
}

// tpc tree of all runs; nullptr if an input file is missing
TChain* open_chain(const char* result_subdir, const char* func)
{
  TChain* chain = new TChain("tpc");
  for(int run : runnumbers){
    string inroot = Form("/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/%s/run0%d_DstTPCHelixCalibration.root", result_subdir, run);
    if(gSystem->AccessPathName(inroot.c_str())){
      Error(func, "cannot open input ROOT file: %s", inroot.c_str());
      delete chain;
      return nullptr;
    }
    chain->Add(inroot.c_str());
  }
  return chain;
}

// Pads without their own offset (status 2) get the mean offset of measured
// pads (status 0, 1) in the same layer within +-w rows, w = 2, 5, 10 in turn
// (full-ring layers wrap around). Filled pads get status 3.
int fill_from_neighbors(vector<vector<double>>& d, vector<vector<int>>& status)
{
  const int windows[] = {2, 5, 10};
  int n_filled = 0;
  for(int layer = 0; layer < NumOfLayersTPC; layer++){
    const int n_row = (int)d[layer].size();
    const vector<int> measured = status[layer];
    for(int row = 0; row < n_row; row++){
      if(measured[row] != 2) continue;
      for(int w : windows){
        double sum = 0.;
        int n = 0;
        for(int k = -w; k <= w; k++){
          int r = row + k;
          if(tpc::IsCircularLayer(layer)) r = (r + n_row) % n_row;
          if(k == 0 || r < 0 || r >= n_row || measured[r] == 2) continue;
          sum += d[layer][r];
          n++;
        }
        if(n > 0){
          d[layer][row] = sum / n;
          status[layer][row] = 3;
          n_filled++;
          break;
        }
      }
    }
  }
  return n_filled;
}

// status: 0 = gaus fit, 1 = fallback mean around peak, 2 = too few entries
int find_peak(TH1* h, double& mean, double& error, double& sigma)
{
  mean = 0.; error = 0.; sigma = 0.;
  if(!h || h->GetEntries() < min_entries) return 2;

  const double peak = h->GetBinCenter(h->GetMaximumBin());
  h->GetXaxis()->SetRangeUser(peak - 3., peak + 3.);
  mean  = h->GetMean();
  sigma = h->GetRMS();
  error = h->GetMeanError();
  h->GetXaxis()->SetRange(0, 0);

  TF1 f("f_peak", "gaus", -10., 10.);
  int status = 1;
  double m = mean, s = sigma;
  for(int it = 0; it < 3; it++){
    if(s <= 0.) break;
    f.SetParameters(h->GetMaximum(), m, s);
    if(h->Fit(&f, "QN0", "", m - 1.5*s, m + 1.5*s) != 0) break;
    const double fm = f.GetParameter(1);
    const double fs = fabs(f.GetParameter(2));
    if(fabs(fm - peak) > 3. || fs <= 0. || fs > 5.) break;
    m = fm; s = fs;
    mean = m; sigma = s; error = f.GetParError(1);
    status = 0;
  }
  return status;
}

void pad_y_offset(const char* result_subdir = "calibration",
                  const char* param_in_name = "TPCParam_e72_20260626",
                  int iteration = 1,
                  bool size1_only = false,
                  bool fill_empty = true,
                  Long64_t max_event = -1)
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);

  const string result_dir = Form("result/%s", result_subdir);
  const string param_dir = Form("param_history/%s", result_subdir);
  gSystem->mkdir(result_dir.c_str(), kTRUE);
  gSystem->mkdir(param_dir.c_str(), kTRUE);

  const char* suffix = size1_only ? "_size1" : "";
  const string label = run_label("run", "_");
  string outpdf = Form("result/%s/pad-y-offset-%s_%d%s.pdf", result_subdir, label.c_str(), iteration, suffix);
  string outroot = Form("result/%s/pad-y-offset-%s_%d%s.root", result_subdir, label.c_str(), iteration, suffix);
  string param_in = Form("param_history/%s/%s", result_subdir, param_in_name);
  string param_out = Form("param_history/%s/TPCParam_e72_%s_padyoffset%d%s", result_subdir, label.c_str(), iteration, suffix);
  string summary_out = Form("result/%s/pad-y-offset-%s_%d%s.txt", result_subdir, label.c_str(), iteration, suffix);

  auto c1 = new TCanvas("c1", "c1", 800, 800);

  TPaveText* title = new TPaveText(0.1, 0.1, 0.9, 0.9, "NDC");
  title->AddText("pad-y-offset.cc");
  title->AddText("Pad-by-pad TPC Y offset from exclusive residual");
  title->AddText(run_label("run", ", run").c_str());
  title->AddText("input root  : runXXXXX_DstTPCHelixCalibration.root");
  title->AddText(Form("input param : %s", param_in.c_str()));
  title->AddText(Form("output param: %s", param_out.c_str()));
  title->AddText(Form("min entries : %d", min_entries));
  title->AddText(Form("cuts: exclusive fit, not accidental, #chi^{2} < %.0f", max_chisqr));
  title->AddText(Form("beam: skip r_{in} < %.0f mm (track), r_{ex} = %.0f mm (hit)", r_limit_beam, r_limit_beam));
  if(size1_only) title->AddText("cluster size == 1 only");
  TDatime now;
  title->AddText(Form("Generated at: %04d-%02d-%02d %02d:%02d:%02d",
                      now.GetYear(), now.GetMonth(), now.GetDay(),
                      now.GetHour(), now.GetMinute(), now.GetSecond()));
  title->Draw();
  c1->Print((outpdf + "(").c_str());

  TChain* tree = open_chain(result_subdir, "pad_y_offset");
  if(!tree){
    c1->Print((outpdf + ")").c_str());
    return;
  }
  vector<int>* is_accidental = nullptr;
  vector<int>* is_beam = nullptr;
  vector<double>* helix_r = nullptr;
  vector<vector<double>>* r_ex = nullptr;
  vector<vector<double>>* cl_size = nullptr;
  vector<int>* is_fitted_ex = nullptr;
  vector<double>* chisqr = nullptr;
  vector<vector<double>>* hitlayer = nullptr;
  vector<vector<double>>* hitrow = nullptr;
  vector<vector<double>>* res_y = nullptr;
  tree->SetBranchStatus("*", 0);
  for(auto name : {"is_accidental", "is_beam", "helix_r", "r_ex", "track_cluster_size", "is_fitted_ex", "chisqr", "hitlayer", "hitrow", "residual_ex_y"})
    tree->SetBranchStatus(name, 1);
  tree->SetBranchAddress("is_accidental", &is_accidental);
  tree->SetBranchAddress("is_beam", &is_beam);
  tree->SetBranchAddress("helix_r", &helix_r);
  tree->SetBranchAddress("r_ex", &r_ex);
  tree->SetBranchAddress("track_cluster_size", &cl_size);
  tree->SetBranchAddress("is_fitted_ex", &is_fitted_ex);
  tree->SetBranchAddress("chisqr", &chisqr);
  tree->SetBranchAddress("hitlayer", &hitlayer);
  tree->SetBranchAddress("hitrow", &hitrow);
  tree->SetBranchAddress("residual_ex_y", &res_y);

  // per-pad residual Y histograms (not written)
  TH1::AddDirectory(kFALSE);
  vector<vector<TH1D*>> h_res(NumOfLayersTPC);
  for(int layer = 0; layer < NumOfLayersTPC; layer++){
    const int n_row = (int)tpc::padParameter[layer][tpc::kNumOfPad];
    for(int row = 0; row < n_row; row++)
      h_res[layer].push_back(new TH1D(Form("h_res_y_%02d_%03d", layer, row), "", 200, -10., 10.));
  }

  const Long64_t n_event = (max_event > 0 && max_event < tree->GetEntries())
    ? max_event : tree->GetEntries();
  for(Long64_t ev = 0; ev < n_event; ev++){
    if(ev % 50000 == 0) cout << "event " << ev << " / " << n_event << endl;
    tree->GetEntry(ev);
    for(size_t it = 0; it < is_fitted_ex->size(); it++){
      if((*is_fitted_ex)[it] != 1) continue;
      if((*is_accidental)[it] != 0) continue;
      if((*chisqr)[it] >= max_chisqr) continue;
      if((*is_beam)[it] == 1 && (*helix_r)[it] < r_limit_beam + 1.) continue;
      for(size_t ih = 0; ih < (*hitlayer)[it].size(); ih++){
        if(fabs((*r_ex)[it][ih] - r_limit_beam) < 1.) continue;
        if(size1_only && (int)(*cl_size)[it][ih] != 1) continue;
        const double ry = (*res_y)[it][ih];
        if(!std::isfinite(ry)) continue;
        const int layer = (int)(*hitlayer)[it][ih];
        const int row = (int)(*hitrow)[it][ih];
        if(layer < 0 || layer >= NumOfLayersTPC ||
           row < 0 || row >= (int)h_res[layer].size()) continue;
        h_res[layer][row]->Fill(ry);
      }
    }
  }
  TH1::AddDirectory(kTRUE);

  // per-pad offsets
  vector<vector<double>> dy(NumOfLayersTPC), dy_err(NumOfLayersTPC), sigma(NumOfLayersTPC);
  vector<vector<int>> nent(NumOfLayersTPC), status(NumOfLayersTPC);
  int n_status[3] = {0, 0, 0};

  TH1D* h_dy = new TH1D("h_dy", "Pad Y offset;#DeltaY [mm];Pads", 200, -2., 2.);
  TH1D* h_sig = new TH1D("h_sig", "Pad Y residual width;#sigma_{Y} [mm];Pads", 100, 0., 3.);
  TH2D* h_dy_layer = new TH2D("h_dy_layer", "Pad Y offset vs layer;Layer;#DeltaY [mm]",
                              NumOfLayersTPC, -0.5, NumOfLayersTPC - 0.5, 200, -2., 2.);
  TH2D* h_dy_map = new TH2D("h_dy_map", "Pad Y offset [mm];Layer;Row",
                            NumOfLayersTPC, -0.5, NumOfLayersTPC - 0.5, 250, -0.5, 249.5);
  TH2D* h_nent_map = new TH2D("h_nent_map", "Entries;Layer;Row",
                              NumOfLayersTPC, -0.5, NumOfLayersTPC - 0.5, 250, -0.5, 249.5);

  for(int layer = 0; layer < NumOfLayersTPC; layer++){
    const int n_row = (int)tpc::padParameter[layer][tpc::kNumOfPad];
    dy[layer].assign(n_row, 0.);
    dy_err[layer].assign(n_row, 0.);
    sigma[layer].assign(n_row, 0.);
    nent[layer].assign(n_row, 0);
    status[layer].assign(n_row, 2);
    for(int row = 0; row < n_row; row++){
      TH1D* h = h_res[layer][row];
      nent[layer][row] = (int)h->GetEntries();
      status[layer][row] = find_peak(h, dy[layer][row], dy_err[layer][row], sigma[layer][row]);
      n_status[status[layer][row]]++;
      h_nent_map->Fill(layer, row, nent[layer][row]);
      if(status[layer][row] < 2){
        h_dy->Fill(dy[layer][row]);
        h_sig->Fill(sigma[layer][row]);
        h_dy_layer->Fill(layer, dy[layer][row]);
        h_dy_map->Fill(layer, row, dy[layer][row]);
      }
    }
  }

  const int n_filled = fill_empty ? fill_from_neighbors(dy, status) : 0;
  for(int layer = 0; layer < NumOfLayersTPC; layer++)
    for(int row = 0; row < (int)dy[layer].size(); row++)
      if(status[layer][row] == 3) h_dy_map->Fill(layer, row, dy[layer][row]);

  TFile* fout = new TFile(outroot.c_str(), "RECREATE");
  h_dy->Write();
  h_sig->Write();
  h_dy_layer->Write();
  h_dy_map->Write();
  h_nent_map->Write();

  c1->Clear(); h_dy->Draw(); c1->Print(outpdf.c_str());
  c1->Clear(); h_sig->Draw(); c1->Print(outpdf.c_str());
  c1->Clear(); h_dy_layer->Draw("colz"); c1->Print(outpdf.c_str());
  c1->Clear(); c1->SetRightMargin(0.15);
  h_dy_map->SetMinimum(-1.); h_dy_map->SetMaximum(1.);
  h_dy_map->Draw("colz"); c1->Print(outpdf.c_str());
  c1->Clear(); c1->SetLogz();
  h_nent_map->Draw("colz"); c1->Print(outpdf.c_str());
  c1->SetLogz(0); c1->SetRightMargin(0.1);

  ofstream summary(summary_out.c_str());
  summary << "# runs layer row nent status dy dy_err sigma\n";
  for(int layer = 0; layer < NumOfLayersTPC; layer++){
    for(int row = 0; row < (int)dy[layer].size(); row++){
      summary << label << " "
              << layer << " "
              << row << " "
              << nent[layer][row] << " "
              << status[layer][row] << " "
              << setprecision(6) << dy[layer][row] << " "
              << setprecision(6) << dy_err[layer][row] << " "
              << setprecision(6) << sigma[layer][row] << "\n";
    }
  }
  summary.close();

  ifstream fin(param_in.c_str());
  if(!fin.is_open()){
    Error("pad_y_offset", "cannot open input parameter file: %s", param_in.c_str());
    fout->Close();
    c1->Print((outpdf + ")").c_str());
    return;
  }

  ofstream param(param_out.c_str());
  if(!param.is_open()){
    Error("pad_y_offset", "cannot open output parameter file: %s", param_out.c_str());
    fout->Close();
    c1->Print((outpdf + ")").c_str());
    return;
  }

  bool in_tpc_y = false;
  bool saw_tpc_y_data = false;
  int updated_rows = 0;
  string line;

  while(getline(fin, line)){
    if(line.find("# TPC Y") != string::npos){
      in_tpc_y = true;
      param << line << "\n";
      continue;
    }

    if(in_tpc_y){
      istringstream iss(line);
      int layer, row, aty;
      double p0, p1;
      if((iss >> layer >> row >> aty >> p0 >> p1)){
        saw_tpc_y_data = true;
        if(0 <= layer && layer < NumOfLayersTPC && aty == 2 &&
           0 <= row && row < (int)dy[layer].size() &&
           status[layer][row] != 2 && p1 != 0.){
          const double new_p0 = p0 + dy[layer][row] / p1;
          param << setw(6) << layer
                << setw(7) << row
                << setw(7) << aty
                << setw(18) << fixed << setprecision(8) << new_p0
                << setw(18) << fixed << setprecision(8) << p1
                << "\n";
          updated_rows++;
          continue;
        }
      }
      else if(saw_tpc_y_data && line.find('#') != string::npos){
        in_tpc_y = false;
      }
    }

    param << line << "\n";
  }

  fin.close();
  param.close();

  c1->Clear();
  TPaveText* done = new TPaveText(0.1, 0.1, 0.9, 0.9, "NDC");
  done->AddText("TPC Y parameter update (pad by pad)");
  done->AddText("ResidualY peak per pad: gaus fit (fallback: mean)");
  done->AddText("Applied: p0_new = p0 + dY / p1");
  done->AddText(Form("gaus fit %d / fallback %d / too few entries %d",
                     n_status[0], n_status[1], n_status[2]));
  done->AddText(Form("filled from neighbors %d / unchanged %d", n_filled, n_status[2] - n_filled));
  done->AddText(Form("updated rows: %d", updated_rows));
  done->AddText(Form("output param: %s", param_out.c_str()));
  done->AddText(Form("fit summary : %s", summary_out.c_str()));
  done->Draw();
  c1->Print((outpdf + ")").c_str());

  fout->Close();
}
