#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TDatime.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TPaveText.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

using namespace std;

const int NCobo = 8;
int runnumber = 2594; // overwritten by cobo_clock(..., run) when run > 0
const bool param_update = false;

Double_t ClockShiftFunc(Double_t *x, Double_t *par)
{
  return par[0] * TMath::Freq((x[0] - par[1]) / par[2])+par[3];
}

// Peak of the residual Y in groups of xGroup clock bins: the local maximum of
// the group, refined twice by the mean within +-yWindow. Groups with fewer
// than minEntries in the window are left empty.
TH1D* PeakTrace(TH2D *h, const char *name, int xGroup = 20, double minEntries = 50.)
{
  const double yWindow = 3.0;
  const int nx = h->GetNbinsX();
  const int ny = h->GetNbinsY();
  TH1D *htrace = new TH1D(name, Form("%s;Clock Time [ns];Residual Y peak [mm]", h->GetTitle()),
                          nx / xGroup, h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
  vector<double> proj(ny + 2);
  for(int ix0 = 1; ix0 <= nx; ix0 += xGroup){
    std::fill(proj.begin(), proj.end(), 0.);
    for(int ix = ix0; ix < ix0 + xGroup && ix <= nx; ix++)
      for(int iy = 1; iy <= ny; iy++) proj[iy] += h->GetBinContent(ix, iy);
    // local maximum of the 3-bin running sum
    int imax = 0; double vmax = 0.;
    for(int iy = 2; iy < ny; iy++){
      const double v = proj[iy-1] + proj[iy] + proj[iy+1];
      if(v > vmax){ vmax = v; imax = iy; }
    }
    if(imax == 0) continue;
    double center = h->GetYaxis()->GetBinCenter(imax);
    double sw = 0., swy = 0., swy2 = 0.;
    for(int it = 0; it < 3; it++){
      sw = 0.; swy = 0.; swy2 = 0.;
      for(int iy = 1; iy <= ny; iy++){
        const double y = h->GetYaxis()->GetBinCenter(iy);
        if(proj[iy] <= 0 || fabs(y - center) > yWindow) continue;
        sw += proj[iy]; swy += proj[iy] * y; swy2 += proj[iy] * y * y;
      }
      if(sw <= 0) break;
      center = swy / sw;
    }
    if(sw < minEntries) continue;
    const double rms = sqrt(TMath::Max(swy2 / sw - center * center, 1.e-6));
    const int bin = (ix0 - 1) / xGroup + 1;
    htrace->SetBinContent(bin, center);
    htrace->SetBinError(bin, rms / sqrt(sw));
  }
  return htrace;
}

// Best single upward step of the peak trace: scan the split point and take the
// smallest weighted sum of squares around the two levels (jump > minJump).
bool FindClockJump(TH1D *htrace, double &x_step, double &y_left, double &jump)
{
  const double minJump = 1.0;
  vector<double> x, y, w;
  for(int i = 1; i <= htrace->GetNbinsX(); i++){
    if(htrace->GetBinError(i) <= 0) continue;
    x.push_back(htrace->GetBinCenter(i));
    y.push_back(htrace->GetBinContent(i));
    w.push_back(1. / pow(htrace->GetBinError(i), 2));
  }
  const int n = x.size();
  double best = -1.;
  for(int k = 2; k <= n - 2; k++){
    double swl = 0., swyl = 0., swr = 0., swyr = 0.;
    for(int i = 0; i < k; i++){ swl += w[i]; swyl += w[i] * y[i]; }
    for(int i = k; i < n; i++){ swr += w[i]; swyr += w[i] * y[i]; }
    const double l = swyl / swl, r = swyr / swr;
    if(r - l < minJump) continue;
    double sse = 0.;
    for(int i = 0; i < n; i++) sse += w[i] * pow(y[i] - (i < k ? l : r), 2);
    if(best < 0 || sse < best){
      best = sse;
      x_step = 0.5 * (x[k - 1] + x[k]);
      y_left = l;
      jump = r - l;
    }
  }
  return best >= 0;
}

// Refine the step position with a finer trace (0.2 ns) within +-1.5 ns of the
// coarse step, keeping the two levels of the coarse scan.
double RefineClockJump(TH2D *h, const char *name, double x_step, double y_left, double jump)
{
  TH1D *hfine = PeakTrace(h, name, 4, 20.);
  double best = -1., x_best = x_step;
  for(double t = x_step - 1.5; t <= x_step + 1.5; t += 0.05){
    double sse = 0.;
    for(int i = 1; i <= hfine->GetNbinsX(); i++){
      const double x = hfine->GetBinCenter(i);
      if(hfine->GetBinError(i) <= 0 || fabs(x - x_step) > 4.) continue;
      const double level = x < t ? y_left : y_left + jump;
      sse += pow((hfine->GetBinContent(i) - level) / hfine->GetBinError(i), 2);
    }
    if(best < 0 || sse < best){ best = sse; x_best = t; }
  }
  delete hfine;
  return x_best;
}

void UpdateCoboParameter(const char* infile,
                         const char* outfile,
			 const double p0fit[],
                         const double p1fit[],
                         const int NCobo)
{
  std::ifstream fin(infile);
  std::ofstream fout(outfile);

  std::string line;
  bool inCobo = false;
  int idx = 0;

  while(std::getline(fin, line)){

    if(line.find("Coboparameter") != std::string::npos){
      inCobo = true;
      idx = 0;
      fout << line << "\n";
      continue;
    }

    if(inCobo && idx >= NCobo){
      inCobo = false;
    }

    if(inCobo){
      std::stringstream ss(line);

      int cobo, dummy, aty;
      double oldp0, oldp1, oldp2;

      if(ss >> cobo >> dummy >> aty >> oldp0 >> oldp1 >> oldp2){

        fout << std::setw(8)  << cobo
             << std::setw(8)  << dummy
             << std::setw(8)  << aty
             << std::setw(16) << std::fixed << std::setprecision(8) << -80
             << std::setw(16) << std::fixed << std::setprecision(8) << p1fit[idx]
             << std::setw(16) << std::fixed << std::setprecision(8) << oldp2
             << "\n";

        std::cout << "update cobo idx " << idx
                  << " : " << oldp0 << " " << oldp1
                  << " -> " << p0fit[idx] << " " << p1fit[idx]
                  << std::endl;

        idx++;
        continue;
      }
    }

    fout << line << "\n";
  }

  std::cout << "Total updated Cobo lines = " << idx << std::endl;
}


void cobo_clock(const char* result_subdir = "cobo-phase", int run = -1){
  gROOT->SetBatch(kTRUE);
  if(run > 0) runnumber = run;
  const string result_dir = Form("result/%s", result_subdir);
  gSystem->mkdir(result_dir.c_str(), kTRUE);

  
  TFile *file = TFile::Open(Form("~/data/JPARC2025Nov_root/%s/run0%d_DstTPCHitBcOutTracking.root",result_subdir,runnumber),"read");
  if(!file || file->IsZombie()){
    cerr << "cannot open DstTPCHitBcOutTracking of run " << runnumber << endl;
    return;
  }
  TString histFmt = "TPCHit_ResY_vs_ClockTime_CoBo%d_RawClock";
  TString histFmt_cor = "TPCHit_ResY_vs_ClockTime_CoBo%d";

  string outpdf = Form("%s/cobo-clock-run0%d.pdf", result_dir.c_str(),runnumber);
  TFile *fout = new TFile(Form("%s/cobo-clock-run0%d.root",result_dir.c_str(),runnumber),"RECREATE");
  
  // 4 x 2 near-square pads
  gStyle->SetPaperSize(28, 14); // ROOT caps the PDF page at 29.7 cm
  TCanvas *c1 = new TCanvas("c1","c1", 1600, 800);
  
  gStyle->SetOptStat(0);
  TPaveText *p = new TPaveText(0.1,0.1,0.9,0.9,"NDC");
  p->AddText("cobo-clock.cc");
  p->AddText("CoBo Clocktime Phaseshift Correction");
  p->AddText(Form("run0%d",runnumber));
  TDatime now;
  p->AddText(Form("Generated at: %04d-%02d-%02d %02d:%02d:%02d",now.GetYear(),now.GetMonth(),now.GetDay(),now.GetHour(),now.GetMinute(),now.GetSecond()));
  p->Draw();
  c1->Print((outpdf + "(").c_str());

  // page 2: raw clock, step fitted to the peak trace
  c1->Clear();
  c1->Divide(4,2);
  TF1 *fshift[NCobo];
  TH2D *h2[NCobo];
  TH2D *h2_cor[NCobo];
  double p0_fit[NCobo];
  double p1_fit[NCobo];
  for (int icobo = 0; icobo < NCobo; ++icobo) {
    h2[icobo] = (TH2D*)file->Get(Form(histFmt, icobo));
    h2[icobo]->RebinY(2);
    TH1D *htrace = PeakTrace(h2[icobo], Form("htrace_cobo%d", icobo));

    double x_step = 0., y_left = 0., jump = 0.;
    if(!FindClockJump(htrace, x_step, y_left, jump))
      cout << "no step found for cobo " << icobo << endl;
    x_step = RefineClockJump(h2[icobo], Form("hfine_cobo%d", icobo), x_step, y_left, jump);
    cout << "cobo " << icobo << " step scan: p1 = " << x_step << ", jump = " << jump << endl;

    fshift[icobo] = new TF1(Form("fshift%d",icobo),ClockShiftFunc,-60,60,4);
    const double p2 = 0.01;
    fshift[icobo]->SetParameters(jump, x_step, p2, y_left);
    fshift[icobo]->SetParLimits(0, 0.5*jump, 2.*jump);
    fshift[icobo]->SetParLimits(1, x_step-1.0, x_step+1.0);
    fshift[icobo]->FixParameter(2, p2);
    fshift[icobo]->SetParLimits(3, y_left-1.0, y_left+1.0);
    htrace->Fit(fshift[icobo], "Q0");
    fshift[icobo]->SetLineColor(kRed);
    fshift[icobo]->SetLineWidth(2);
    fshift[icobo]->SetNpx(2000);

    c1->cd(icobo+1);
    gPad->SetRightMargin(0.12);
    h2[icobo]->SetTitle(Form("CoBo%d",icobo));
    h2[icobo]->GetYaxis()->SetRangeUser(y_left-10., y_left+jump+10.);
    h2[icobo]->Draw("colz");
    fshift[icobo]->Draw("same");

    htrace->Write();
    h2[icobo]->Write();
    fshift[icobo]->Write();
    p0_fit[icobo] = fshift[icobo]->GetParameter(0) * -1 / 0.055;
    p1_fit[icobo] = fshift[icobo]->GetParameter(1);
    cout << "cobo " << icobo << " fit: p0 = " << p0_fit[icobo] << ", p1 = " << p1_fit[icobo] << endl;
  }
  c1->Print(outpdf.c_str());

  // page 3: clock corrected in the DST with the TPCPRM CoBo parameters
  c1->Clear();
  c1->Divide(4,2);
  for(int icobo=0;icobo<NCobo;icobo++){
    h2_cor[icobo] = (TH2D*)file->Get(Form(histFmt_cor, icobo));
    h2_cor[icobo]->RebinY(2);
    TH1D *htrace = PeakTrace(h2_cor[icobo], Form("htrace_cor_cobo%d", icobo));
    double ymean = 0., sw = 0.;
    for(int i = 1; i <= htrace->GetNbinsX(); i++){
      if(htrace->GetBinError(i) <= 0) continue;
      ymean += htrace->GetBinContent(i); sw += 1.;
    }
    if(sw > 0) ymean /= sw;
    c1->cd(icobo+1);
    gPad->SetRightMargin(0.12);
    h2_cor[icobo]->SetTitle(Form("CoBo%d (TPCPRM corrected)",icobo));
    h2_cor[icobo]->GetXaxis()->SetRangeUser(-60., 60.);
    h2_cor[icobo]->GetYaxis()->SetRangeUser(ymean-10., ymean+10.);
    h2_cor[icobo]->Draw("colz");
    htrace->SetMarkerStyle(20);
    htrace->SetMarkerSize(0.4);
    htrace->SetMarkerColor(kRed);
    htrace->SetLineColor(kRed);
    htrace->Draw("e same");
    h2_cor[icobo]->Write();
    htrace->Write();
  }
  c1->Print((outpdf + ")").c_str());

  fout->Close();

  // one line per run: fitted p0 (as in TPCPRM) and p1 of each CoBo
  ofstream summary(Form("%s/cobo-clock-summary.txt", result_dir.c_str()), ios::app);
  summary << runnumber;
  for(int icobo = 0; icobo < NCobo; icobo++)
    summary << fixed << setprecision(3) << " " << p0_fit[icobo] << " " << p1_fit[icobo];
  summary << "\n";

  if(param_update){
    UpdateCoboParameter("param_history/TPCParam_e72_run02447_yoffset",
			Form("param_history/TPCParam_e72_run0%d",runnumber),
			p0_fit, p1_fit, NCobo);
  }
}
