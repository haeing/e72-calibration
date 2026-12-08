// Run-by-run check of the BHT offsets of bht-offset.cc: applies the shifts
// of the period (<offset>.txt) to the BtofCheck tree of one run (only the
// HDPRM BHT offsets change, so this is the same as rerunning the analyzer)
// and prints one line: run, kaon peak of each BHT segment (mean, RMS over
// segments with > minK entries), kaon peak of all segments, TRIG-C on-time
// pion peak (error, sigma, entries), before and after; then the times
// relative to the trigger (BH2 is the reference): BH2 MeanTime and CTime0
// peaks of events with one BH2 entry, and the BHT CMeanTime peak of the
// kaon pairs (before the offsets).
// Run:
//   root -l -b -q 'btof-runcheck.cc+("run02290_BtofCheck.root", "offset_735_2.txt", "run02290.chk")'
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH1D.h>
#include <TF1.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "DetectorID.hh"

namespace {
const Double_t kT0Half = 5.;
const Int_t    kTrigC  = 18;
Bool_t Peak(TH1D* h, Double_t lo, Double_t hi, Double_t w, Double_t& m, Double_t& s,
            Double_t& e, Double_t minN)
{
  m = s = e = 0;
  if (h->Integral(h->FindBin(lo), h->FindBin(hi)) < minN) return false;
  h->GetXaxis()->SetRangeUser(lo, hi);
  const Double_t x0 = h->GetBinCenter(h->GetMaximumBin());
  h->GetXaxis()->SetRange();
  TF1 g("g", "gaus", x0 - w, x0 + w);
  g.SetParameters(h->GetBinContent(h->FindBin(x0)), x0, 0.3);
  if (h->Fit(&g, "Q0R") != 0) return false;
  m = g.GetParameter(1); s = TMath::Abs(g.GetParameter(2)); e = g.GetParError(1);
  return TMath::Abs(m - x0) < w;
}
}

void btof_runcheck(const char* file, const char* offsetTxt, const char* out,
                   Double_t minK = 300.,
                   Double_t kOnTime = 1.5)  // [ns] TRIG-C: |BH2 MeanTime| of the trigger particle
{
  std::vector<Double_t> shift(NumOfSegBHT, 0.);
  {
    std::ifstream in(offsetTxt);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      Int_t s, ok; Double_t kb, sh;
      if (is >> s >> ok >> kb >> sh && s >= 0 && s < NumOfSegBHT) shift[s] = sh;
    }
  }
  TFile f(file);
  auto t = static_cast<TTree*>(f.Get("btof"));
  if (!t) return;
  TTreeReader r(t);
  TTreeReaderValue<UInt_t>                run(r, "run_number");
  TTreeReaderValue<std::vector<Double_t>> tp(r, "trig_pat");
  TTreeReaderValue<std::vector<Int_t>>    bhtSeg(r, "bhtSeg"), bh2Seg(r, "bh2Seg");
  TTreeReaderValue<std::vector<Float_t>>  ctU(r, "bhtCTU"), ctD(r, "bhtCTD"),
    mt2(r, "bh2MeanTime"), ct02(r, "bh2CTime0");
  std::vector<TH1D*> hk[2];
  for (Int_t a = 0; a < 2; ++a)
    for (Int_t s = 0; s < NumOfSegBHT; ++s)
      hk[a].push_back(new TH1D(Form("hk%d_%d", a, s), "", 300, -10., 5.));
  TH1D hkAll[2] = {TH1D("ka0", "", 600, -15., 15.), TH1D("ka1", "", 600, -15., 15.)};
  TH1D hc[2] = {TH1D("hc0", "", 600, -15., 15.), TH1D("hc1", "", 600, -15., 15.)};
  TH1D hMt("hMt", "", 1000, -10., 10.), hCt0("hCt0", "", 1000, -10., 10.),
    hBhtK("hBhtK", "", 1000, -20., 0.);
  UInt_t runNo = 0;
  while (r.Next()) {
    runNo = *run;
    Bool_t trigC = false;
    for (auto x : *tp) if (Int_t(x) == kTrigC) trigC = true;
    const Bool_t single = bh2Seg->size() == 1;
    if (single) { hMt.Fill(mt2->at(0)); hCt0.Fill(ct02->at(0)); }
    for (std::size_t j = 0; j < bh2Seg->size(); ++j) {
      if (TMath::Abs(mt2->at(j)) >= kT0Half) continue;
      const Bool_t c = trigC && single && TMath::Abs(mt2->at(j)) < kOnTime;
      for (std::size_t i = 0; i < bhtSeg->size(); ++i) {
        const Int_t s = bhtSeg->at(i);
        if (s < 0 || s >= NumOfSegBHT) continue;
        const Double_t b0 = 0.5*(ctU->at(i) + ctD->at(i)) - ct02->at(j);
        if (TMath::IsNaN(b0)) continue;
        if (single && b0 > -7. && b0 < -3.5) hBhtK.Fill(0.5*(ctU->at(i) + ctD->at(i)));
        for (Int_t a = 0; a < 2; ++a) {
          const Double_t b = b0 + (a ? shift[s] : 0.);
          hk[a][s]->Fill(b); hkAll[a].Fill(b);
          if (c) hc[a].Fill(b);
        }
      }
    }
  }
  FILE* fo = fopen(out, "w");
  fprintf(fo, "%u", runNo);
  for (Int_t a = 0; a < 2; ++a) {
    Double_t s1 = 0, s2 = 0; Int_t n = 0;
    for (Int_t s = 0; s < NumOfSegBHT; ++s) {
      Double_t m, sg, e;
      // a kaon peak inside the window (edge segments with few kaons give a
      // fit on the pion tail at the upper edge) and narrow
      if (Peak(hk[a][s], -8., -3., 0.5, m, sg, e, minK) && sg < 0.4 && e < 0.05
          && m > -7.5 && m < -3.5) { s1 += m; s2 += m*m; ++n; }
    }
    const Double_t mean = n ? s1/n : 0., rms = n > 1 ? TMath::Sqrt(TMath::Max(0., s2/n - mean*mean)) : 0.;
    Double_t km, ks, ke, pm, ps, pe;
    Peak(&hkAll[a], -8., -3., 0.5, km, ks, ke, 300.);
    const Bool_t okC = Peak(&hc[a], -3., 3., 0.4, pm, ps, pe, 100.);
    fprintf(fo, "\t%.4f\t%.4f\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.0f", mean, rms, n, km, ks,
            okC ? pm : -99., pe, ps, hc[a].Integral(hc[a].FindBin(-1.), hc[a].FindBin(1.)));
  }
  {
    Double_t m, sg, e;
    Peak(&hMt, -5., 5., 0.5, m, sg, e, 100.);  fprintf(fo, "\t%.4f", m);
    Peak(&hCt0, -5., 5., 0.5, m, sg, e, 100.); fprintf(fo, "\t%.4f", m);
    Peak(&hBhtK, -20., 0., 0.5, m, sg, e, 100.); fprintf(fo, "\t%.4f", m);
  }
  fprintf(fo, "\n");
  fclose(fo);
}
