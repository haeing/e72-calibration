// BHT time offsets for one run period, from the bin/BtofCheck tree
// (usr/UserBtofCheck.cc). btof = BHT CMeanTime - BH2 CTime0.
//
// Samples (BH2 MeanTime in T0_Time):
//   kaon       : btof within kKWin of the kaon peak (narrow, sigma ~0.25 ns).
//   TRIG-C pion: events with TriggerFlag TRIG-C (seg 18, no BAC veto), one
//                BH2 hit entry with |MeanTime| < kOnTime (the trigger
//                particle), btof near 0.
//   The pions of the BAC-vetoed triggers (TRIG-A/B/D) are not used: they are
//   mostly pions that escaped the BAC veto and are biased in time (up to
//   -1 ns, segment dependent); and the BH2 ADC (one gate per event) does not
//   belong to hits off the trigger time, so their walk correction is wrong.
// Offsets (the walk, HDPHC, is not changed):
//   1. kaon peak of each BHT segment to the common kaon peak (median over
//      segments);
//   2. one shift for all segments: TRIG-C pion peak of all segments to 0.
//   The same shift on U and D: HDPRM BHT TDC row, time = (tdc - p0)*p1,
//   p0 -> p0 - shift/p1. Segments without a kaon peak keep the input p0 and
//   get only the common shift.
// Checks (PDF): btof per BHT / BH2 segment before and after; kaon and TRIG-C
// pion btof vs BHT dE and vs BH2 dE (walk); per segment kaon peak, TRIG-C
// pion peak and their difference after.
// Output: <out>_HDPRM, <out>.txt, <out>.pdf.
// Run:
//   root -l -b -q 'bht-offset.cc+("files.txt", "offset_735_2",
//      "param/HDPRM/HodoParam_tpchit_test")'
//   files.txt: one BtofCheck ROOT file per line.
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMath.h>
#include <TString.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "DetectorID.hh"

namespace {
const Double_t kT0Half  = 5.;   // USER T0_Time
const Int_t    kTrigC   = 18;   // TriggerFlag segment of TRIG-C-PS
const Double_t kKWin    = 0.75; // [ns]
const Double_t kPiWin   = 1.0;  // [ns]

struct Pair {
  Short_t s1, s2;
  Bool_t  trigC;   // TRIG-C event, single on-time BH2 entry
  Float_t cmt;     // BHT CMeanTime (input parameters)
  Float_t ct0;     // BH2 CTime0
  Float_t deBht;   // BHT (dE_U + dE_D)/2
  Float_t deBh2;   // BH2 (dE_U + dE_D)/2
};

Bool_t Peak(TH1D* h, Double_t lo, Double_t hi, Double_t w, Double_t& m, Double_t& s,
            Double_t& e, Double_t minN = 100.)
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

void bht_offset(const char* fileList, const char* out, const char* prmIn,
                Long64_t maxEvPerRun = 300000,
                Double_t kOnTime = 1.5)  // [ns] TRIG-C: |BH2 MeanTime| of the trigger particle
{
  std::vector<Pair> pairs;
  std::ifstream fl(fileList);
  std::string fn;
  Int_t nFiles = 0;
  while (fl >> fn) {
    TFile f(fn.c_str());
    auto t = static_cast<TTree*>(f.Get("btof"));
    if (!t) continue;
    ++nFiles;
    TTreeReader r(t);
    TTreeReaderValue<std::vector<Double_t>> tp(r, "trig_pat");
    TTreeReaderValue<std::vector<Int_t>>    bhtSeg(r, "bhtSeg"), bh2Seg(r, "bh2Seg");
    TTreeReaderValue<std::vector<Float_t>>  ctU(r, "bhtCTU"), ctD(r, "bhtCTD"),
      deU(r, "bhtDeU"), deD(r, "bhtDeD"), de2U(r, "bh2DeU"), de2D(r, "bh2DeD"),
      mt2(r, "bh2MeanTime"), ct02(r, "bh2CTime0");
    Long64_t n = 0;
    while (r.Next()) {
      Bool_t trigC = false;
      for (auto x : *tp) if (Int_t(x) == kTrigC) trigC = true;
      // all TRIG-C events; the others up to maxEvPerRun
      if (!trigC && n >= maxEvPerRun) continue;
      if (!trigC) ++n;
      const Bool_t single = bh2Seg->size() == 1;
      for (std::size_t j = 0; j < bh2Seg->size(); ++j) {
        if (TMath::Abs(mt2->at(j)) >= kT0Half) continue;
        const Bool_t c = trigC && single && TMath::Abs(mt2->at(j)) < kOnTime;
        for (std::size_t i = 0; i < bhtSeg->size(); ++i) {
          const Int_t s1 = bhtSeg->at(i), s2 = bh2Seg->at(j);
          if (s1 < 0 || s1 >= NumOfSegBHT || s2 < 0 || s2 >= NumOfSegBH2) continue;
          const Float_t cmt = 0.5*(ctU->at(i) + ctD->at(i));
          if (TMath::IsNaN(cmt) || TMath::IsNaN(ct02->at(j))) continue;
          pairs.push_back({Short_t(s1), Short_t(s2), c, cmt, ct02->at(j),
                           Float_t(0.5*(deU->at(i) + deD->at(i))),
                           Float_t(0.5*(de2U->at(j) + de2D->at(j)))});
        }
      }
    }
  }
  Long64_t nC = 0;
  for (auto& p : pairs) if (p.trigC) ++nC;
  printf("%d files, %zu pairs, %lld TRIG-C on-time pairs\n", nFiles, pairs.size(), nC);
  if (pairs.empty()) return;

  std::vector<Double_t> shift(NumOfSegBHT, 0.);
  auto btof = [&](const Pair& p) { return p.cmt + shift[p.s1] - p.ct0; };

  TH2D bBht("bBht", "before, all triggers;BHT segment;btof [ns]", NumOfSegBHT, -0.5, NumOfSegBHT-0.5, 300, -10., 5.);
  TH2D bBhtC("bBhtC", "before, TRIG-C on-time;BHT segment;btof [ns]", NumOfSegBHT, -0.5, NumOfSegBHT-0.5, 300, -10., 5.);
  for (auto& p : pairs) { bBht.Fill(p.s1, btof(p)); if (p.trigC) bBhtC.Fill(p.s1, btof(p)); }

  // 1. kaon peak per BHT segment -> common kaon peak
  std::vector<Double_t> kIn(NumOfSegBHT, 0.);
  std::vector<Bool_t> okK(NumOfSegBHT, false);
  {
    std::vector<TH1D*> h(NumOfSegBHT);
    for (Int_t s = 0; s < NumOfSegBHT; ++s) h[s] = new TH1D(Form("hk%d", s), "", 600, -15., 15.);
    for (auto& p : pairs) h[p.s1]->Fill(btof(p));
    for (Int_t s = 0; s < NumOfSegBHT; ++s) {
      Double_t m, sg, e;
      okK[s] = Peak(h[s], -8., -3., 0.5, m, sg, e, 300.) && sg < 0.6;
      kIn[s] = m;
      delete h[s];
    }
  }
  std::vector<Double_t> kv;
  for (Int_t s = 0; s < NumOfSegBHT; ++s) if (okK[s]) kv.push_back(kIn[s]);
  if (kv.empty()) { printf("no kaon peak\n"); return; }
  std::sort(kv.begin(), kv.end());
  const Double_t kRef = kv[kv.size()/2];
  for (Int_t s = 0; s < NumOfSegBHT; ++s) if (okK[s]) shift[s] = kRef - kIn[s];

  // 2. common shift: TRIG-C pion peak of all segments -> 0
  TH1D hC("hC", "", 600, -15., 15.);
  for (auto& p : pairs) if (p.trigC) hC.Fill(btof(p));
  Double_t piC, sC, eC;
  if (!Peak(&hC, -3., 3., 0.4, piC, sC, eC)) { printf("no TRIG-C pion peak\n"); return; }
  for (Int_t s = 0; s < NumOfSegBHT; ++s) shift[s] -= piC;
  printf("kaon ref %.4f ns, TRIG-C pion (after K alignment) %.4f +- %.4f ns (sigma %.3f) -> 0\n",
         kRef, piC, eC, sC);

  // ---- after
  TH2D aBht("aBht", "after, all triggers;BHT segment;btof [ns]", NumOfSegBHT, -0.5, NumOfSegBHT-0.5, 300, -10., 5.);
  TH2D aBhtC("aBhtC", "after, TRIG-C on-time;BHT segment;btof [ns]", NumOfSegBHT, -0.5, NumOfSegBHT-0.5, 300, -10., 5.);
  TH2D aBh2("aBh2", "after, all triggers;BH2 segment;btof [ns]", NumOfSegBH2, -0.5, NumOfSegBH2-0.5, 300, -10., 5.);
  TH2D kBhtDe("kBhtDe", "kaon after;BHT dE (U+D)/2;btof - kaon peak [ns]", 60, 0.5, 1.7, 100, -1., 1.);
  TH2D kBh2De("kBh2De", "kaon after;BH2 dE (U+D)/2;btof - kaon peak [ns]", 40, 0., 4., 100, -1., 1.);
  TH2D cBhtDe("cBhtDe", "TRIG-C pion after;BHT dE (U+D)/2;btof [ns]", 60, 0.5, 1.7, 100, -1.5, 1.5);
  TH2D cBh2De("cBh2De", "TRIG-C pion after;BH2 dE (U+D)/2;btof [ns]", 40, 0., 4., 100, -1.5, 1.5);
  std::vector<TH1D*> hs(NumOfSegBHT), hcs(NumOfSegBHT);
  for (Int_t s = 0; s < NumOfSegBHT; ++s) {
    hs[s] = new TH1D(Form("ha%d", s), "", 600, -15., 15.);
    hcs[s] = new TH1D(Form("hc%d", s), "", 600, -15., 15.);
  }
  const Double_t kAfter = kRef - piC;
  for (auto& p : pairs) {
    const Double_t b = btof(p);
    aBht.Fill(p.s1, b); aBh2.Fill(p.s2, b); hs[p.s1]->Fill(b);
    if (TMath::Abs(b - kAfter) < kKWin) { kBhtDe.Fill(p.deBht, b - kAfter); kBh2De.Fill(p.deBh2, b - kAfter); }
    if (p.trigC) {
      aBhtC.Fill(p.s1, b); hcs[p.s1]->Fill(b);
      if (TMath::Abs(b) < kPiWin) { cBhtDe.Fill(p.deBht, b); cBh2De.Fill(p.deBh2, b); }
    }
  }
  FILE* fo = fopen(Form("%s.txt", out), "w");
  fprintf(fo, "# %d files, %zu pairs, %lld TRIG-C on-time pairs\n", nFiles, pairs.size(), nC);
  fprintf(fo, "# kaon ref %.4f ns, TRIG-C pion %.4f +- %.4f ns (sigma %.3f) before the common shift\n",
          kRef, piC, eC, sC);
  fprintf(fo, "#seg\tokK\tkaonBefore\tshift[ns]\tkaonAfter\tkaonSigma\tpiCAfter\tpiCErr\tpiCSigma\tnPiC\n");
  TGraphErrors gK, gPi, gD;
  for (Int_t s = 0; s < NumOfSegBHT; ++s) {
    Double_t km = 0, ks = 0, ke = 0, pm = 0, ps = 0, pe = 0;
    const Bool_t a = Peak(hs[s], -8., -3., 0.5, km, ks, ke, 300.);
    const Bool_t c = Peak(hcs[s], -2., 2., 0.4, pm, ps, pe, 50.);
    const Double_t nPi = hcs[s]->Integral(hcs[s]->FindBin(-kPiWin), hcs[s]->FindBin(kPiWin));
    fprintf(fo, "%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.0f\n", s, Int_t(okK[s]),
            kIn[s], shift[s], a ? km : 0., ks, c ? pm : 0., pe, ps, nPi);
    if (a && okK[s]) { gK.SetPoint(gK.GetN(), s, km); gK.SetPointError(gK.GetN()-1, 0, ke); }
    if (c) { gPi.SetPoint(gPi.GetN(), s, pm); gPi.SetPointError(gPi.GetN()-1, 0, pe); }
    if (a && c && okK[s]) {
      gD.SetPoint(gD.GetN(), s, pm - km);
      gD.SetPointError(gD.GetN()-1, 0, TMath::Sqrt(pe*pe + ke*ke));
    }
    delete hs[s]; delete hcs[s];
  }
  fclose(fo);

  // ---- HDPRM
  {
    std::ifstream in(prmIn);
    std::ofstream o(Form("%s_HDPRM", out));
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      Int_t cid, pl, seg, at, ud; Double_t p0, p1;
      if (line.empty() || line[0] == '#' || !(is >> cid >> pl >> seg >> at >> ud >> p0 >> p1)
          || cid != DetIdBHT || at != 1 || ud > 1 || seg >= NumOfSegBHT) {
        o << line << "\n"; continue;
      }
      o << Form("%d\t%d\t%d\t%d\t%d\t%.10g\t%.10g", cid, pl, seg, at, ud,
                p0 - shift[seg]/p1, p1) << "\n";
    }
  }

  // ---- PDF
  gStyle->SetOptStat(0);
  TCanvas c("c", "", 800, 800);
  c.SetCanvasSize(800, 800);
  c.SetLeftMargin(0.13); c.SetRightMargin(0.14);
  TString pages;
  Int_t ip = 0;
  auto print = [&]() {
    const TString eps = Form("%s_p%d.eps", out, ip++);
    c.Print(eps);
    pages += " " + eps;
  };
  c.SetLogz();
  for (TH2D* h : {&bBht, &aBht, &bBhtC, &aBhtC, &aBh2}) { h->Draw("colz"); print(); }
  for (TH2D* h : {&kBhtDe, &kBh2De, &cBhtDe, &cBh2De}) {
    h->Draw("colz");
    TProfile* p = h->ProfileX(Form("%s_pfx", h->GetName()));
    p->SetLineColor(kRed); p->SetMarkerColor(kRed); p->SetMarkerStyle(20); p->SetMarkerSize(0.5);
    p->Draw("same");
    print();
  }
  c.SetLogz(0);
  auto drawG = [&](TGraphErrors& g, const char* title, Double_t lo, Double_t hi) {
    TH1D fr(Form("fr%d", ip), title, 1, -0.5, NumOfSegBHT-0.5);
    fr.SetMinimum(lo); fr.SetMaximum(hi); fr.Draw();
    g.SetMarkerStyle(20); g.SetMarkerSize(0.7); g.Draw("P");
    print();
  };
  drawG(gK, "kaon peak after;BHT segment;peak [ns]", kAfter - 0.5, kAfter + 0.5);
  drawG(gPi, "TRIG-C pion peak after;BHT segment;peak [ns]", -1., 1.);
  drawG(gD, "TRIG-C pion - kaon after;BHT segment;[ns]", -kAfter - 0.7, -kAfter + 0.7);
  gSystem->Exec(Form("gs -q -dNOPAUSE -dBATCH -dEPSCrop -sDEVICE=pdfwrite"
                     " -sOutputFile=%s.pdf%s && rm -f%s", out, pages.Data(), pages.Data()));
}
