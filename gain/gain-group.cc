#include "TEllipse.h"
#include "TLine.h"
#include "TPolyLine.h"
#include "TText.h"
#include "TLatex.h"
#include "../TPCPadHelper.hh"
#include "../TPCEventDisplayHelper.hh"

#include <fstream>
#include <sstream>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TDatime.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2Poly.h"
#include "TPaveText.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

using namespace std;

// Pad gain check (todo 13): MIP pion cluster dE per pad from DstTPCGainCalibration
// (gain_cut_flag == 0x1f: MIP pion, |y| < 50 mm, alpha cut, cluster size 1, valid pad).
// The Landau MPV of each pad should be 200 (target of the TPC ADC gain, type 0).
// Output: result/gain-check/gain-check-<label>.{pdf,root,txt} (gain_group: gain-group-<label>); txt lines: padid layer row entries mpv mpv_err
// Same check from the per-pad cluster dE histograms (hist_de<pad>) of physics-padgain-k18.cc,
// summed over the runs of one period (result/<Init>_run<a>-<b>/gain-run0XXXX_<gain>.root).
// gain_group("2447,2451,2454,2458", "I5-4runs_r0", "r0", "result/I5_run2447-2468") -> <outdir>/gain-group-<label>.{pdf,root,txt}
void gain_group(const char* runs = "2615,2619", const char* label = "test", const char* gain = "s4", const char* outdir_in = "result/all")
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetPaperSize(20, 20);
  const char* data_subdir = gain;
  vector<TH1D*> h(NumOfPadTPC, nullptr);
  stringstream ss(runs); string tok;
  while(getline(ss, tok, ',')){
    TString path = gSystem->GetFromPipe(Form("ls result/*/gain-run%05d_%s.root 2>/dev/null | head -1", atoi(tok.c_str()), gain));
    TFile* f = path.IsNull() ? nullptr : TFile::Open(path);
    if(!f || f->IsZombie()){ printf("missing run %s\n", tok.c_str()); continue; }
    for(int p = 0; p < NumOfPadTPC; p++){
      TH1D* x = (TH1D*)f->Get(Form("hist_de%d", p));
      if(!x) continue;
      if(!h[p]){ h[p] = (TH1D*)x->Clone(Form("hde%d", p)); h[p]->SetDirectory(nullptr); }
      else h[p]->Add(x);
    }
    f->Close();
  }
  TString outdir = outdir_in;
  gSystem->mkdir(outdir, kTRUE);
  TString base = Form("%s/gain-group-%s", outdir.Data(), label);
  auto map = tpcdisp::MakeTPCPadMap("mpv_map", Form("%s Landau MPV / 200;Z [mm];X [mm]", label));
  auto hmpv = new TH1D("hmpv", Form("%s;Landau MPV of the MIP cluster dE;pads", label), 120, 100, 340);
  auto hlay = new TH1D("hlay", Form("%s;layer;mean MPV", label), 32, 0, 32);
  vector<double> sl(32, 0), nl(32, 0);
  ofstream txt((base + ".txt").Data());
  txt << "# padid layer row entries mpv mpv_err  (" << data_subdir << " runs " << runs << ")\n";
  for(int p = 0; p < NumOfPadTPC; p++){
    if(!h[p] || h[p]->GetEntries() < 50) continue;
    TF1* f = nullptr; double mpv = -1, err = 0;
    for(int rb : {1, 2, 4}){
      TH1D* hc = (TH1D*)h[p]->Clone(Form("hc%d_%d", p, rb)); hc->Rebin(rb);
      f = new TF1(Form("f%d", p), "landau", 100, 700); f->SetParameters(hc->GetMaximum(), 200, 33);
      hc->Fit(f, "RQ0N");
      if(f->GetNDF() > 0 && f->GetParameter(1) > 50 && f->GetParameter(1) < 350){ mpv = f->GetParameter(1); err = f->GetParError(1); delete hc; break; }
      delete hc;
    }
    if(mpv < 0) continue;
    const int layer = tpc::getLayerID(p), row = tpc::getRowID(p);
    txt << p << " " << layer << " " << row << " " << h[p]->GetEntries() << " " << mpv << " " << err << "\n";
    map->SetBinContent(p + 1, mpv / 200.);
    hmpv->Fill(mpv); sl[layer] += mpv; nl[layer] += 1;
  }
  txt.close();
  for(int l = 0; l < 32; l++) if(nl[l] > 0) hlay->SetBinContent(l + 1, sl[l] / nl[l]);
  TCanvas* c = new TCanvas("c", "c", 1000, 1000);
  TPaveText* pt = new TPaveText(0.1, 0.1, 0.9, 0.9, "NDC");
  pt->AddText("gain-check.cc"); pt->AddText(Form("%s : runs %s", label, runs));
  pt->AddText("MIP pion cluster dE per pad (cluster size 1, |y|<50 mm), Landau MPV; target 200");
  pt->AddText(Form("pads fitted %d, mean MPV %.1f, rms %.1f", (int)hmpv->GetEntries(), hmpv->GetMean(), hmpv->GetRMS()));
  TDatime now; pt->AddText(Form("Generated at: %04d-%02d-%02d %02d:%02d", now.GetYear(), now.GetMonth(), now.GetDay(), now.GetHour(), now.GetMinute()));
  pt->Draw(); c->Print(base + ".pdf(");
  c->Clear(); c->Divide(1, 2); c->cd(1); hmpv->Draw(); c->cd(2); gPad->SetGrid(); hlay->SetMinimum(150); hlay->SetMaximum(250); hlay->Draw("hist");
  c->Print(base + ".pdf");
  c->Clear(); gPad->SetRightMargin(0.15); map->SetMinimum(0.8); map->SetMaximum(1.2); map->Draw("colz");
  c->Print(base + ".pdf)");
  TFile out(base + ".root", "recreate"); map->Write(); hmpv->Write(); hlay->Write(); out.Close();
  printf("RESULT %s pads %d meanMPV %.2f rms %.2f\n", label, (int)hmpv->GetEntries(), hmpv->GetMean(), hmpv->GetRMS());
}
