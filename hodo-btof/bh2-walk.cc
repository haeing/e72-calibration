// BH2 time-walk refit (HDPHC Type 1, per segment and side) for one run
// period, from the bin/BtofCheck tree (usr/UserBtofCheck.cc).
//   ct = t - p0/sqrt(|dE - p1|) + p2
// Sample: the trigger particle only, so that the BH2 ADC (one gate per event)
// belongs to the hit: events with one BH2 entry and |MeanTime| < kOnTime.
//   kaon: btof within kKWin of the kaon peak (all triggers);
//   pion: TRIG-C events (no BAC veto), btof within kPiWin of the pion peak.
// Reference: the BHT CMeanTime with the per-run BHT offsets applied
// (shift(run, seg) = S(period, seg) + c(run), from bht-offset.cc and
// make-run-params.py), so the run-by-run BHT movement does not smear dt.
// The U and D walks of a segment are fitted together on the BH2 mean time,
// which does not depend on the hit position along the slab (dE_U and dE_D
// and t_U and t_D each do; a fit of each side alone takes the position
// dependence into the walk):
//   (t_U + t_D)/2 - BHT CMeanTime = c + isK*d
//        + [p0/sqrt(|dE_U - p1|) + p0/sqrt(|dE_D - p1|)]/2
// The mean time fixes only the sum of the U and D walks; U and D share p0 and
// p1 (fitted alone, one side takes all the walk and the other none).
// least squares over the hits, |residual| < kResCut after each of 4 passes;
// d (kaon - pion TOF) free per segment.
// BH2 stays the reference: p2 keeps the mean correction of each segment and
// side over the sample unchanged, so BH2 Time0 does not move on average; only
// its dE dependence changes.
// Output: <out>_HDPHC (input HDPHC with the BH2 Type 1 rows replaced),
// <out>.txt, <out>.pdf (per segment dt vs dE with the old and new curves;
// kaon and pion btof vs BH2 dE before / after).
// fileList: one BtofCheck file per line, optionally followed by the
// bht-offset.cc table of its period (default: periodOffset), so that runs of
// several periods and beam momenta can be fitted together.
// Run:
//   root -l -b -q 'bh2-walk.cc+("files.txt", "bh2walk_735_5",
//      "param/HDPHC/HodoPHCParam_02293", "offset_735_5.txt", "run_offsets_btof2.tsv")'
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <Math/Functor.h>
#include <Math/Factory.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMath.h>
#include <TString.h>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "DetectorID.hh"

namespace {
const Double_t kT0Half  = 5.;
const Double_t kOnTime  = 1.5;
const Int_t    kTrigC   = 18;
const Double_t kKWin    = 0.8;
const Double_t kPiWin   = 1.2;
const Int_t    kMinPairs = 300;
const Double_t kResCut[4] = {2.0, 1.2, 0.9, 0.8}; // [ns]

struct Walk { Double_t p0, p1, p2; };
inline Double_t Corr(const Walk& w, Double_t de)
{
  Double_t x = TMath::Abs(de - w.p1);
  if (x < 1e-9) x = 1e-9;
  return w.p0/TMath::Sqrt(x) - w.p2; // ct = t - Corr
}
struct Hit {
  Short_t s2; Short_t grp; Bool_t isK;
  Float_t t[2], de[2], off2, cmt; // BH2 raw t, dE, Time0 offset; BHT CMeanTime (shifted)
};
Walk bh2In[NumOfSegBH2][2], bh2New[NumOfSegBH2][2];
Bool_t okNew[NumOfSegBH2][2];

Bool_t Peak(TH1D* h, Double_t lo, Double_t hi, Double_t w, Double_t& m)
{
  m = 0;
  if (h->Integral(h->FindBin(lo), h->FindBin(hi)) < 100) return false;
  h->GetXaxis()->SetRangeUser(lo, hi);
  const Double_t x0 = h->GetBinCenter(h->GetMaximumBin());
  h->GetXaxis()->SetRange();
  TF1 g("g", "gaus", x0 - w, x0 + w);
  g.SetParameters(h->GetBinContent(h->FindBin(x0)), x0, 0.3);
  if (h->Fit(&g, "Q0R") != 0) return false;
  m = g.GetParameter(1);
  return true;
}
}

void bh2_walk(const char* fileList, const char* out, const char* phcIn,
              const char* periodOffset, const char* runOffsets,
              Long64_t maxEvPerRun = 400000)
{
  // input walk
  {
    std::ifstream in(phcIn);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      Int_t cid, pl, seg, ud, type, np; Double_t p0, p1, p2;
      if (!(is >> cid >> pl >> seg >> ud >> type >> np >> p0 >> p1 >> p2)) continue;
      if (cid == DetIdBH2 && type == 1 && ud <= 1 && seg < NumOfSegBH2)
        bh2In[seg][ud] = bh2New[seg][ud] = {p0, p1, p2};
    }
  }
  // BHT shifts: S(period, seg) + c(run)
  // BHT period offsets S(period, seg), one table per offset file
  std::vector<std::string> grpName;
  std::vector<std::vector<Double_t>> grpS;
  auto group = [&](const std::string& path) {
    for (std::size_t g = 0; g < grpName.size(); ++g) if (grpName[g] == path) return Int_t(g);
    std::vector<Double_t> S(NumOfSegBHT, 0.);
    std::ifstream in(path);
    if (!in) printf("cannot open %s\n", path.c_str());
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      Int_t s, ok; Double_t kb, sh;
      if (is >> s >> ok >> kb >> sh && s >= 0 && s < NumOfSegBHT) S[s] = sh;
    }
    grpName.push_back(path); grpS.push_back(S);
    return Int_t(grpName.size() - 1);
  };
  std::map<Int_t, Double_t> cRun;
  {
    std::ifstream in(runOffsets);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      Int_t run; std::string period; Double_t D, K, c;
      if (is >> run >> period >> D >> K >> c) cRun[run] = c;
    }
  }

  std::vector<Hit> hits;
  std::ifstream fl(fileList);
  std::string fline;
  Int_t nFiles = 0, nNoC = 0;
  while (std::getline(fl, fline)) {
    std::istringstream fis(fline);
    std::string fn, op;
    if (!(fis >> fn) || fn[0] == '#') continue;
    if (!(fis >> op)) op = periodOffset;
    const Int_t grp = group(op);
    const std::vector<Double_t>& S = grpS[grp];
    TFile f(fn.c_str());
    auto t = static_cast<TTree*>(f.Get("btof"));
    if (!t) continue;
    ++nFiles;
    TTreeReader r(t);
    TTreeReaderValue<UInt_t>                runNo(r, "run_number");
    TTreeReaderValue<std::vector<Double_t>> tp(r, "trig_pat");
    TTreeReaderValue<std::vector<Int_t>>    bhtSeg(r, "bhtSeg"), bh2Seg(r, "bh2Seg");
    TTreeReaderValue<std::vector<Float_t>>  ctU(r, "bhtCTU"), ctD(r, "bhtCTD"),
      t2U(r, "bh2TU"), t2D(r, "bh2TD"), ct2U(r, "bh2CTU"), ct2D(r, "bh2CTD"),
      de2U(r, "bh2DeU"), de2D(r, "bh2DeD"), mt2(r, "bh2MeanTime"), ct02(r, "bh2CTime0");
    Long64_t n = 0;
    Double_t c = 0.;
    Bool_t first = true;
    while (r.Next()) {
      if (first) {
        first = false;
        if (cRun.count(*runNo)) c = cRun[*runNo]; else { c = 0.; ++nNoC; }
      }
      if (bh2Seg->size() != 1 || TMath::Abs(mt2->at(0)) >= kOnTime) continue;
      Bool_t trigC = false;
      for (auto x : *tp) if (Int_t(x) == kTrigC) trigC = true;
      if (!trigC && n >= maxEvPerRun) continue;
      ++n;
      const Float_t off = ct02->at(0) - 0.5*(ct2U->at(0) + ct2D->at(0));
      for (std::size_t i = 0; i < bhtSeg->size(); ++i) {
        const Int_t s1 = bhtSeg->at(i);
        if (s1 < 0 || s1 >= NumOfSegBHT) continue;
        const Double_t cmt = 0.5*(ctU->at(i) + ctD->at(i)) + S[s1] + c;
        const Double_t b = cmt - ct02->at(0); // btof after the BHT offsets
        Hit h{Short_t(bh2Seg->at(0)), Short_t(grp), false, {t2U->at(0), t2D->at(0)},
              {de2U->at(0), de2D->at(0)}, off, Float_t(cmt)};
        if (TMath::IsNaN(b) || TMath::IsNaN(h.t[0]) || TMath::IsNaN(h.t[1])
            || TMath::IsNaN(h.de[0]) || TMath::IsNaN(h.de[1])) continue;
        // kaon window around the expected kaon peak is set below; keep both
        if (trigC && TMath::Abs(b) < kPiWin) { h.isK = false; hits.push_back(h); }
        else if (b < -3. && b > -8.)        { h.isK = true;  hits.push_back(h); }
      }
    }
  }
  // kaon peak after the BHT offsets, per offset file (beam momentum and
  // period); keep the kaon window and move the kaons of each group by the
  // difference of its peak to the mean peak, so that one d per segment holds
  auto ct0In = [&](const Hit& h) {
    return 0.5*(h.t[0] - Corr(bh2In[h.s2][0], h.de[0]) + h.t[1] - Corr(bh2In[h.s2][1], h.de[1])) + h.off2;
  };
  const Int_t nGrp = grpName.size();
  std::vector<Double_t> kPeakG(nGrp, -5.);
  std::vector<Long64_t> nKG(nGrp, 0);
  for (Int_t g = 0; g < nGrp; ++g) {
    TH1D hk(Form("hk%d", g), "", 500, -10., 0.);
    for (auto& h : hits) if (h.isK && h.grp == g) hk.Fill(h.cmt - ct0In(h));
    Peak(&hk, -8., -3., 0.5, kPeakG[g]);
  }
  {
    std::vector<Hit> keep;
    for (auto& h : hits) {
      if (!h.isK) { keep.push_back(h); continue; }
      if (TMath::Abs(h.cmt - ct0In(h) - kPeakG[h.grp]) < kKWin) { keep.push_back(h); ++nKG[h.grp]; }
    }
    hits.swap(keep);
  }
  Double_t kPeak = 0, nw = 0;
  for (Int_t g = 0; g < nGrp; ++g) { kPeak += kPeakG[g]*nKG[g]; nw += nKG[g]; }
  kPeak = nw > 0 ? kPeak/nw : -5.;
  for (auto& h : hits) if (h.isK) h.cmt -= kPeakG[h.grp] - kPeak;
  for (Int_t g = 0; g < nGrp; ++g)
    printf("  %s: kaon peak %.3f ns, %lld kaon hits\n", grpName[g].c_str(), kPeakG[g], nKG[g]);
  Long64_t nK = 0, nPi = 0;
  for (auto& h : hits) (h.isK ? nK : nPi)++;
  printf("%d files (%d without a run offset), kaon peak %.3f ns, %lld kaon and %lld TRIG-C pion hits\n",
         nFiles, nNoC, kPeak, nK, nPi);

  // fit per segment: U and D together on the mean time
  FILE* fo = fopen(Form("%s.txt", out), "w");
  fprintf(fo, "# %d files, kaon peak %.4f, %lld kaon, %lld TRIG-C pion\n", nFiles, kPeak, nK, nPi);
  fprintf(fo, "#seg\tud\tok\tnPi\tnK\tp0\tp1\tp2\td(K-pi)\tp0In\tp1In\tp2In\n");
  std::vector<Double_t> dFit(NumOfSegBH2, 0.), cFit(NumOfSegBH2, 0.);
  for (Int_t s = 0; s < NumOfSegBH2; ++s) {
    std::vector<const Hit*> v;
    Long64_t np = 0, nk = 0;
    for (auto& h : hits) if (h.s2 == s) { v.push_back(&h); (h.isK ? nk : np)++; }
    okNew[s][0] = okNew[s][1] = false;
    if (np + nk >= kMinPairs && nk >= kMinPairs/2) {
      std::vector<Char_t> use(v.size(), 1);
      // parameters: c, d, p0, p1 (U and D)
      auto resid = [&](const Hit& h, const Double_t* x) {
        Double_t aU = TMath::Abs(h.de[0] - x[3]); if (aU < 1e-6) aU = 1e-6;
        Double_t aD = TMath::Abs(h.de[1] - x[3]); if (aD < 1e-6) aD = 1e-6;
        return 0.5*(h.t[0] + h.t[1]) - h.cmt - x[0] - (h.isK ? x[1] : 0.)
          - 0.5*x[2]*(1./TMath::Sqrt(aU) + 1./TMath::Sqrt(aD));
      };
      auto chi2 = [&](const Double_t* x) {
        Double_t sum = 0;
        for (std::size_t i = 0; i < v.size(); ++i)
          if (use[i]) { const Double_t r = resid(*v[i], x); sum += r*r; }
        return sum;
      };
      std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
      ROOT::Math::Functor fn(chi2, 4);
      m->SetFunction(fn);
      m->SetPrintLevel(-1);
      m->SetMaxFunctionCalls(20000);
      // start: input walk, c from the pion (or kaon) mean
      Double_t c0 = 0, n0 = 0;
      for (auto* h : v) {
        const Double_t r = 0.5*(h->t[0] + h->t[1]) - h->cmt
          - 0.5*(Corr(bh2In[s][0], h->de[0]) + bh2In[s][0].p2 + Corr(bh2In[s][1], h->de[1]) + bh2In[s][1].p2);
        if (!h->isK) { c0 += r; ++n0; }
      }
      c0 = n0 > 0 ? c0/n0 : 0.;
      m->SetVariable(0, "c", c0, 0.01);
      m->SetVariable(1, "d", 5.1, 0.01);
      m->SetLimitedVariable(2, "p0", 0.5*(bh2In[s][0].p0 + bh2In[s][1].p0), 0.05, 0., 30.);
      m->SetLimitedVariable(3, "p1", TMath::Min(0.5*(bh2In[s][0].p1 + bh2In[s][1].p1), 0.1), 0.02, -3., 0.15);
      Bool_t ok = false;
      for (Int_t pass = 0; pass < 4; ++pass) {
        ok = m->Minimize();
        const Double_t* x = m->X();
        for (std::size_t i = 0; i < v.size(); ++i)
          use[i] = TMath::Abs(resid(*v[i], x)) < kResCut[pass];
      }
      if (ok) {
        const Double_t* x = m->X();
        cFit[s] = x[0]; dFit[s] = x[1];
        for (Int_t ud = 0; ud < 2; ++ud) {
          Walk w{x[2], x[3], 0.};
          // same mean correction as the input over this sample (BH2 Time0)
          Double_t so = 0, sn = 0;
          for (auto* h : v) { so += Corr(bh2In[s][ud], h->de[ud]); sn += Corr(w, h->de[ud]); }
          w.p2 = (sn - so)/v.size();
          bh2New[s][ud] = w;
          okNew[s][ud] = true;
        }
      }
    }
    for (Int_t ud = 0; ud < 2; ++ud) {
      const Walk& w = bh2New[s][ud];
      fprintf(fo, "%d\t%d\t%d\t%lld\t%lld\t%.5f\t%.5f\t%.5f\t%.4f\t%.5f\t%.5f\t%.5f\n", s, ud,
              Int_t(okNew[s][ud]), np, nk, w.p0, w.p1, w.p2, dFit[s],
              bh2In[s][ud].p0, bh2In[s][ud].p1, bh2In[s][ud].p2);
    }
  }
  fclose(fo);

  // HDPHC
  {
    std::ifstream in(phcIn);
    std::ofstream o(Form("%s_HDPHC", out));
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      Int_t cid, pl, seg, ud, type, np;
      if (line.empty() || line[0] == '#' || !(is >> cid >> pl >> seg >> ud >> type >> np)
          || cid != DetIdBH2 || type != 1 || ud > 1 || seg >= NumOfSegBH2 || !okNew[seg][ud]) {
        o << line << "\n"; continue;
      }
      const Walk& w = bh2New[seg][ud];
      o << Form("%d\t%d\t%d\t%d\t%d\t%d\t%.10g\t%.10g\t%.10g", cid, pl, seg, ud, type, np,
                w.p0, w.p1, w.p2) << "\n";
    }
  }

  // before / after
  TH2D kB("kB", "kaon, before;BH2 dE (U+D)/2;btof - kaon peak [ns]", 40, 0., 4., 120, -1.2, 1.2);
  TH2D kA("kA", "kaon, after;BH2 dE (U+D)/2;btof - kaon peak [ns]", 40, 0., 4., 120, -1.2, 1.2);
  TH2D pB("pB", "TRIG-C pion, before;BH2 dE (U+D)/2;btof [ns]", 40, 0., 4., 120, -1.5, 1.5);
  TH2D pA("pA", "TRIG-C pion, after;BH2 dE (U+D)/2;btof [ns]", 40, 0., 4., 120, -1.5, 1.5);
  TH2D sB("sB", "kaon, before;BH2 segment;btof - kaon peak [ns]", NumOfSegBH2, -0.5, NumOfSegBH2-0.5, 120, -1.2, 1.2);
  TH2D sA("sA", "kaon, after;BH2 segment;btof - kaon peak [ns]", NumOfSegBH2, -0.5, NumOfSegBH2-0.5, 120, -1.2, 1.2);
  TH1D t0B("t0B", "BH2 CTime0 of the sample;CTime0 [ns];hits", 200, -3., 3.);
  TH1D t0A("t0A", "", 200, -3., 3.);
  for (auto& h : hits) {
    const Double_t de = 0.5*(h.de[0] + h.de[1]);
    const Double_t c0 = 0.5*(h.t[0] - Corr(bh2In[h.s2][0], h.de[0]) + h.t[1] - Corr(bh2In[h.s2][1], h.de[1])) + h.off2;
    const Double_t c1 = 0.5*(h.t[0] - Corr(bh2New[h.s2][0], h.de[0]) + h.t[1] - Corr(bh2New[h.s2][1], h.de[1])) + h.off2;
    t0B.Fill(c0); t0A.Fill(c1);
    if (h.isK) {
      kB.Fill(de, h.cmt - c0 - kPeak); kA.Fill(de, h.cmt - c1 - kPeak);
      sB.Fill(h.s2, h.cmt - c0 - kPeak); sA.Fill(h.s2, h.cmt - c1 - kPeak);
    } else { pB.Fill(de, h.cmt - c0); pA.Fill(de, h.cmt - c1); }
  }
  printf("BH2 CTime0 of the sample: mean %.4f -> %.4f ns\n", t0B.GetMean(), t0A.GetMean());

  gStyle->SetOptStat(0);
  TCanvas c("c", "", 800, 800);
  c.SetCanvasSize(800, 800);
  TString pages;
  Int_t ip = 0;
  auto print = [&]() {
    const TString eps = Form("%s_p%d.eps", out, ip++);
    c.Print(eps);
    pages += " " + eps;
  };
  // per segment (seg 3-9 and any refit): mean-time residual of the kaons vs
  // dE_U and dE_D, before (gray) and after (red)
  for (Int_t s = 0; s < NumOfSegBH2; ++s) {
    if (!okNew[s][0]) continue;
    c.Clear(); c.Divide(2, 2);
    TProfile* pr[2][2][2]; // [side][before/after][kaon/pion]
    for (Int_t ud = 0; ud < 2; ++ud)
      for (Int_t a = 0; a < 2; ++a)
        for (Int_t k = 0; k < 2; ++k)
          pr[ud][a][k] = new TProfile(Form("pr%d_%d%d%d", s, ud, a, k),
            Form("BH2 seg %d %s, %s;dE_%s;BH2 mean time - BHT - c [ns]", s,
                 k ? "pion (TRIG-C)" : "kaon", ud ? "vs dE_D" : "vs dE_U", ud ? "D" : "U"),
            20, 0., 4.);
    for (auto& h : hits) {
      if (h.s2 != s) continue;
      const Double_t m0 = 0.5*(h.t[0] - Corr(bh2In[s][0], h.de[0]) + h.t[1] - Corr(bh2In[s][1], h.de[1])) - h.cmt;
      const Double_t m1 = 0.5*(h.t[0] - Corr(bh2New[s][0], h.de[0]) + h.t[1] - Corr(bh2New[s][1], h.de[1])) - h.cmt;
      const Int_t k = h.isK ? 0 : 1;
      for (Int_t ud = 0; ud < 2; ++ud) {
        if (TMath::Abs(m0 - (h.isK ? -kPeak : 0.) - 0.) < 3.) pr[ud][0][k]->Fill(h.de[ud], m0);
        if (TMath::Abs(m1 - (h.isK ? -kPeak : 0.) - 0.) < 3.) pr[ud][1][k]->Fill(h.de[ud], m1);
      }
    }
    for (Int_t k = 0; k < 2; ++k)
      for (Int_t ud = 0; ud < 2; ++ud) {
        c.cd(k*2 + ud + 1);
        const Double_t ref = pr[ud][0][k]->GetMean(2);
        pr[ud][0][k]->SetMinimum(ref - 0.6); pr[ud][0][k]->SetMaximum(ref + 0.6);
        pr[ud][0][k]->SetLineColor(kGray+1); pr[ud][0][k]->SetMarkerColor(kGray+1);
        pr[ud][0][k]->SetMarkerStyle(20); pr[ud][0][k]->SetMarkerSize(0.5);
        pr[ud][1][k]->SetLineColor(kRed); pr[ud][1][k]->SetMarkerColor(kRed);
        pr[ud][1][k]->SetMarkerStyle(20); pr[ud][1][k]->SetMarkerSize(0.5);
        pr[ud][0][k]->Draw(); pr[ud][1][k]->Draw("same");
      }
    print();
  }
  c.Clear();
  c.SetRightMargin(0.14); c.SetLeftMargin(0.13);
  c.SetLogz();
  for (TH2D* h : {&kB, &kA, &pB, &pA, &sB, &sA}) {
    h->Draw("colz");
    TProfile* p = h->ProfileX(Form("%s_pfx", h->GetName()));
    p->SetLineColor(kRed); p->SetMarkerColor(kRed); p->SetMarkerStyle(20); p->SetMarkerSize(0.5);
    p->Draw("same");
    print();
  }
  c.SetLogz(0);
  t0B.SetLineColor(kGray+1); t0A.SetLineColor(kRed);
  t0B.Draw("hist"); t0A.Draw("hist same");
  TLegend l(0.15, 0.75, 0.5, 0.88);
  l.AddEntry(&t0B, Form("before, mean %.3f", t0B.GetMean()), "l");
  l.AddEntry(&t0A, Form("after, mean %.3f", t0A.GetMean()), "l");
  l.Draw();
  print();
  gSystem->Exec(Form("gs -q -dNOPAUSE -dBATCH -dEPSCrop -sDEVICE=pdfwrite"
                     " -sOutputFile=%s.pdf%s && rm -f%s", out, pages.Data(), pages.Data()));
}
