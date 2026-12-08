// Figures of the true-K and BLC beam-track selection of kbeam-norm-factors.cc for
// one or more runs (K-beam-trigger events, files chained; with the per-run BHT
// offsets the K peak is common to all runs of one momentum), one square PDF per figure:
//   <prefix>_bh2time.pdf  BH2 MeanTime of the BHT x BH2 combinations, T0_Time window (lines)
//   <prefix>_btof.pdf     btof of all combinations in T0_Time, K Gaussian fit, K window
//   <prefix>_dx.pdf       BLC track x at BH2 - center of the K-timed BH2 segment
//                         for true K, accepted window (lines)
// Same selection and constants as kbeam-norm-factors.cc.
//
// root -l -b -q -e 'gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")' \
//   -e ".L kbeam-selection-fig.cc+" \
//   -e 'kbeam_selection_fig("run02454_K18Tracking.root,run02456_K18Tracking.root",19,"sel735","735 MeV/c")'
// files: comma-separated list; label: start of the figure titles

#include <memory>
#include <set>
#include <vector>

#include <TChain.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include "DetectorID.hh"

namespace {
const Double_t kBh2YHalf = 50.;
const Double_t kT0Half   = 5.;   // USER T0_Time
const Double_t kNSig     = 4.;   // nominal K window
const Double_t kDxWin    = 12.;  // nominal BH2 dx window

void Style(TH1* h, Int_t col)
{
  h->SetLineColor(col); h->SetLineWidth(2);
  h->GetXaxis()->SetTitleOffset(1.1); h->GetYaxis()->SetTitleOffset(1.4);
}

TCanvas* Canvas(const char* name, Bool_t logy)
{
  auto c = new TCanvas(name, "", 700, 700);
  c->SetLeftMargin(0.15); c->SetRightMargin(0.05); c->SetTopMargin(0.05);
  c->SetBottomMargin(0.12); c->SetTicks(1, 1); c->SetLogy(logy);
  return c;
}

TH1D* Shade(const TH1D& h, Double_t lo, Double_t hi, Int_t col)
{
  auto s = static_cast<TH1D*>(h.Clone(Form("%s_in", h.GetName())));
  for (Int_t b = 1; b <= s->GetNbinsX(); ++b)
    if (s->GetBinCenter(b) < lo || s->GetBinCenter(b) > hi) s->SetBinContent(b, 0);
  s->SetFillColorAlpha(col, 0.35); s->SetLineColor(col); s->SetLineWidth(1);
  return s;
}
}

void kbeam_selection_fig(const char* files, Int_t trigSeg = 19, const char* prefix = "kbeam",
                        const char* label = "")
{
  gStyle->SetPaperSize(20., 20.); gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "");
  gStyle->SetLabelFont(132, "XY"); gStyle->SetTitleFont(132, "XY"); gStyle->SetLegendFont(132);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetTitleFontSize(0.04);
  gStyle->SetLabelSize(0.045, "XY"); gStyle->SetTitleSize(0.05, "XY");
  gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.55); gStyle->SetTitleAlign(23);

  auto t = new TChain("k18");
  std::unique_ptr<TObjArray> fl(TString(files).Tokenize(","));
  for (auto o : *fl) t->Add(static_cast<TObjString*>(o)->GetString());
  const TString trig = Form("Sum$(trig_pat==%d)>0", trigSeg);

  // BH2 MeanTime of the combinations
  TH1D hT0("hT0", Form("%sK-beam trigger: BH2 time of BHT #times BH2 pairs;"
                       "Time [ns];Counts", label), 200, -10., 10.);
  t->Draw("btofBh2MeanTime>>hT0", trig, "goff");

  // btof and the K peak of this run (as kbeam-norm-factors.cc)
  TH1D hk("hk", "", 300, -9., -3.);
  t->Draw("btofAll>>hk", trig + Form("&&abs(btofBh2MeanTime)<%g", kT0Half), "goff");
  const Int_t ib = hk.GetMaximumBin();
  hk.Fit("gaus", "Q0", "", hk.GetBinCenter(ib) - 0.6, hk.GetBinCenter(ib) + 0.6);
  const Double_t kPeak = hk.GetFunction("gaus")->GetParameter(1);
  const Double_t kSig  = hk.GetFunction("gaus")->GetParameter(2);
  TH1D hB("hB", Form("%sK-beam trigger: BHT #times BH2 pairs, |t_{BH2}| < %.0f ns;"
                     "t_{BHT} #minus t_{BH2} [ns];Counts", label, kT0Half), 400, -12., 8.);
  t->Draw("btofAll>>hB", trig + Form("&&abs(btofBh2MeanTime)<%g", kT0Half), "goff");
  TF1 fK("fK", "gaus", kPeak - 3*kSig, kPeak + 3*kSig);
  hB.Fit(&fK, "Q0R");

  // dx of the BLC track nearest to a K-timed BH2 segment, for true K
  TH1D hDx("hDx", Form("%sK-beam trigger, true K: BLC track at BH2;"
                       "x_{BLC} #minus x_{BH2 seg} [mm];Counts", label), 80, -40., 40.);
  TTreeReader r(t);
  TTreeReaderValue<std::vector<Double_t>> trigPat(r, "trig_pat");
  TTreeReaderValue<std::vector<Double_t>> btof(r, "btofAll");
  TTreeReaderValue<std::vector<Int_t>>    btofBh2Seg(r, "btofBh2Seg");
  TTreeReaderValue<std::vector<Double_t>> btofBh2Mt(r, "btofBh2MeanTime");
  TTreeReaderValue<std::vector<Int_t>>    rkStatus(r, "rkStatusBeam");
  TTreeReaderValue<std::vector<Double_t>> xBh2(r, "xBh2");
  TTreeReaderValue<std::vector<Double_t>> yBh2(r, "yBh2");
  Long64_t nTrig = 0, nK = 0, nKTrk = 0;
  while (r.Next()) {
    Bool_t isTrig = false;
    for (auto s : *trigPat) if (Int_t(s) == trigSeg) { isTrig = true; break; }
    if (!isTrig) continue;
    ++nTrig;
    std::set<Int_t> kSegs;
    for (std::size_t i = 0; i < btof->size(); ++i)
      if (TMath::Abs(btof->at(i) - kPeak) < kNSig*kSig && TMath::Abs(btofBh2Mt->at(i)) < kT0Half)
        kSegs.insert(btofBh2Seg->at(i));
    if (kSegs.empty()) continue;
    ++nK;
    Double_t best = 1e9;
    for (std::size_t it = 0; it < rkStatus->size(); ++it) {
      if (rkStatus->at(it) != 1 || TMath::Abs(yBh2->at(it)) >= kBh2YHalf) continue;
      for (auto s : kSegs) {
        if (s < 0 || s >= NumOfSegBH2) continue;
        const Double_t dx = xBh2->at(it) - BH2SegCenter[s];
        if (TMath::Abs(dx) < TMath::Abs(best)) best = dx;
      }
    }
    if (best < 1e8) hDx.Fill(best);
    if (TMath::Abs(best) < kDxWin) ++nKTrk;
  }
  printf("%s: K peak %.3f ns, sigma %.3f ns; trig %lld, true K %lld (f_K %.4f), "
         "with BLC track %lld (eps_BLC %.4f)\n", label, kPeak, kSig, nTrig, nK,
         nTrig ? Double_t(nK)/nTrig : 0., nKTrk, nK ? Double_t(nKTrk)/nK : 0.);

  // figures
  {
    auto c = Canvas("c1", true); Style(&hT0, kBlack); hT0.SetMinimum(0.5);
    hT0.SetMaximum(hT0.GetMaximum()*5); hT0.Draw("hist");
    for (Double_t x : {-kT0Half, kT0Half}) {
      auto l = new TLine(x, 0.5, x, hT0.GetMaximum());
      l->SetLineColor(kRed); l->SetLineWidth(2); l->Draw();
    }
    c->Print(Form("%s_bh2time.pdf", prefix));
  }
  {
    auto c = Canvas("c2", true); Style(&hB, kBlack); hB.SetMinimum(0.5);
    hB.SetMaximum(hB.GetMaximum()*8); hB.Draw("hist");
    auto s = Shade(hB, kPeak - kNSig*kSig, kPeak + kNSig*kSig, kRed); s->Draw("hist same");
    hB.Draw("hist same");
    fK.SetLineColor(kRed + 1); fK.SetLineWidth(2); fK.SetLineStyle(2); fK.Draw("same");
    c->Print(Form("%s_btof.pdf", prefix));
  }
  {
    auto c = Canvas("c3", false); Style(&hDx, kBlack); hDx.SetMinimum(0);
    hDx.SetMaximum(hDx.GetMaximum()*1.15); hDx.Draw("hist");
    for (Double_t x : {-kDxWin, kDxWin}) {
      auto l = new TLine(x, 0, x, hDx.GetMaximum());
      l->SetLineColor(kRed); l->SetLineWidth(2); l->Draw();
    }
    c->Print(Form("%s_dx.pdf", prefix));
  }
}
