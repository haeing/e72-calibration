// Three-counter time resolution BHT / BH2 / HTOF with beam kaons that reach
// the HTOF beam-through segments, with the beam momentum spread taken out
// event by event (K18 tracking), and the HTOF calibration of those segments.
//
// Input
//  - bin/BtofHtof tree "btof" (usr/UserBtofHtof.cc; BHT, BH2, HTOF times),
//    run with the final BHT offsets (btof3) and BH2 walk (bh2walk).
//  - bin/K18Tracking tree "k18" of the same run (optional, "" to skip),
//    joined by event number: delta = dp/p0 and the track position at BH2.
//  - an HDPRM with the HTOF TDC offsets and ADC pedestal / MIP (HodoParam_0):
//    the analysis HDPRM has none for HTOF, so they are applied here.
//
// HTOF calibration (beam-through segments [h0, h1])
//  - t_U, t_D with the TDC offsets of htofPrm; dE_U, dE_D = (ADC - ped)/(MIP - ped).
//  - Walk on the mean time, U and D sharing p0, p1 (as bh2-walk.cc):
//      (t_U + t_D)/2 - BH2 CTime0 = c + isK*d + p0/2 [1/sqrt|dE_U - p1| + 1/sqrt|dE_D - p1|]
//    kaons (all triggers) and TRIG-C pions together.
//  - Writes <out>_HTOF_HDPHC (Type 1 rows for these segments, p2 = mean
//    correction of the sample) and the offset of each segment for which the
//    kaon peak of HTOF - BH2 is the same as that of the reference segment.
//
// Three counters, per event (one kaon BHT entry, one BH2, one HTOF hit):
//    a = t_BH2 - t_BHT,  b = t_HTOF - t_BH2  (means per segment pair removed)
//    var(a) = sT^2 + s2^2 + A,  var(b) = sH^2 + s2^2 + r^2 A,
//    cov(a, b) = -s2^2 + r A   (A: beam momentum spread in a, r = L2/L1)
//  With K18: a and b are fitted linearly against delta; the slopes give the
//  momentum term (A = ka^2 var(delta)), and a - ka*delta, b - kb*delta have
//  none, so s2^2 = -cov, sT, sH follow. Without K18: s2^2 = -cov (low side).
//  Gaussian cores: 3 sigma cuts, variances corrected for the truncation.
//
// BH2 with the track position: (ctU - ctD)/2 against yBh2 per BH2 segment
// (pol1); the width of the rest is the mean-time resolution (U, D alike).
//
// The selected beam particle is the BHT entry within kKWin of kPeakNominal:
// the kaon peak for physics runs, or the pion peak for pion-beam runs (HS off,
// beam to HTOF segment 19: h0 = h1 = 19, no K18 file). The output keeps the word
// "kaon" for it.
// Run:
//   root -l -b -q 'htof-three.cc+("run02378_BtofHtof.root", "run02378_K18Tracking.root",
//      "param/HDPRM/HodoParam_0", -5.16, "three_02378")'
//   root -l -b -q 'htof-three.cc+("run02570_BtofHtof.root", "", "param/HDPRM/HodoParam_0",
//      1.27, "hsoff02570_seg19", 19, 19)'
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TF1.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMath.h>
#include <TString.h>
#include <Math/Functor.h>
#include <Math/Factory.h>
#include <Math/Minimizer.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "DetectorID.hh"

namespace {
const Int_t    kTrigC   = 18;
const Double_t kKWin    = 0.8;  // kaon btof window [ns]
const Double_t kPiWin   = 0.8;
const Double_t kHWin    = 2.5;  // HTOF time window around its peak [ns]
const Double_t kTrunc   = 3.;   // core cut [sigma]
const Double_t kTruncVar = 0.9733; // variance of a Gaussian within +-3 sigma

struct Ev {
  Bool_t isK;
  Short_t sT, sB, sH;
  Float_t tT, tB, tHU, tHD, deU, deD, xB, delta, yB;
  Bool_t hasK18;
  Double_t tH; // after walk
};

Double_t Inv(Double_t de, Double_t p1)
{
  Double_t x = TMath::Abs(de - p1);
  return 1./TMath::Sqrt(TMath::Max(x, 1e-4));
}

// covariance analysis of two residuals with iterative 3-sigma core
void Core2(const std::vector<Double_t>& A, const std::vector<Double_t>& B,
           Double_t& va, Double_t& vb, Double_t& cab, Long64_t& n)
{
  Double_t sa = 1., sb = 1., ma = 0., mb = 0.;
  for (Int_t it = 0; it < 8; ++it) {
    Double_t s1 = 0, s2 = 0; n = 0;
    for (std::size_t i = 0; i < A.size(); ++i)
      if (TMath::Abs(A[i] - ma) < kTrunc*sa && TMath::Abs(B[i] - mb) < kTrunc*sb) { s1 += A[i]; s2 += B[i]; ++n; }
    if (n < 10) return;
    const Double_t ma1 = s1/n, mb1 = s2/n;
    va = vb = cab = 0;
    for (std::size_t i = 0; i < A.size(); ++i)
      if (TMath::Abs(A[i] - ma) < kTrunc*sa && TMath::Abs(B[i] - mb) < kTrunc*sb) {
        const Double_t x = A[i] - ma1, y = B[i] - mb1;
        va += x*x; vb += y*y; cab += x*y;
      }
    va /= n; vb /= n; cab /= n;
    ma = ma1; mb = mb1;
    sa = TMath::Sqrt(va/kTruncVar); sb = TMath::Sqrt(vb/kTruncVar);
  }
  va /= kTruncVar; vb /= kTruncVar; cab /= kTruncVar;
}

Bool_t PeakFit(TH1D* h, Double_t& m, Double_t& s, Double_t w = 0.8)
{
  m = h->GetBinCenter(h->GetMaximumBin()); s = 0;
  if (h->GetEntries() < 100) return false;
  TF1 g("g", "gaus", m - w, m + w);
  g.SetParameters(h->GetMaximum(), m, 0.3);
  if (h->Fit(&g, "Q0R") != 0) return false;
  m = g.GetParameter(1); s = TMath::Abs(g.GetParameter(2));
  return true;
}
}

void htof_three(const char* htofFile, const char* k18File, const char* htofPrm,
                Double_t kPeakNominal, const char* out, Int_t h0 = 19, Int_t h1 = 25)
{
  // HTOF TDC offsets and ADC pedestal / MIP
  Double_t tdcP0[NumOfSegHTOF][2] = {{0}}, tdcP1[NumOfSegHTOF][2] = {{0}};
  Double_t ped[NumOfSegHTOF][2] = {{0}}, mip[NumOfSegHTOF][2] = {{0}};
  {
    std::ifstream in(htofPrm);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      Int_t cid, pl, seg, at, ud; Double_t p0, p1;
      if (!(is >> cid >> pl >> seg >> at >> ud >> p0 >> p1)) continue;
      if (cid != DetIdHTOF || seg >= NumOfSegHTOF || ud > 1) continue;
      if (at == 1) { tdcP0[seg][ud] = p0; tdcP1[seg][ud] = p1; }
      if (at == 0) { ped[seg][ud] = p0; mip[seg][ud] = p1; }
    }
  }
  // K18: event -> delta, yBh2 (one track)
  struct K18 { Float_t delta, yB; };
  std::unordered_map<UInt_t, K18> k18;
  if (k18File && *k18File) {
    TFile f(k18File);
    auto t = static_cast<TTree*>(f.Get("k18"));
    if (t) {
      TTreeReader r(t);
      TTreeReaderValue<UInt_t> ev(r, "event_number");
      TTreeReaderValue<Int_t> nt(r, "ntK18");
      TTreeReaderValue<std::vector<Double_t>> delta(r, "delta"), chi(r, "chisqrK18"), yB(r, "yBh2");
      TTreeReaderValue<std::vector<Int_t>> rk(r, "rkStatusBeam");
      while (r.Next()) {
        if (*nt != 1 || delta->empty() || chi->empty() || chi->at(0) > 20.) continue;
        const Float_t y = (!yB->empty() && !rk->empty() && rk->at(0) == 1) ? yB->at(0) : -9999.f;
        k18[*ev] = {Float_t(delta->at(0)), y};
      }
    }
    printf("K18: %zu events with one track\n", k18.size());
  }
  // HTOF time without the offset of the analysis HDPRM (p0 = 1): add it here
  auto tCorr = [&](Int_t s, Int_t ud, Float_t t) {
    return t + (tdcP0[s][ud] - 1.)*(-tdcP1[s][ud] > 0 ? -tdcP1[s][ud] : 1./1024.);
  };
  auto deN = [&](Int_t s, Int_t ud, Float_t a) {
    const Double_t w = mip[s][ud] - ped[s][ud];
    return w > 1 ? (a - ped[s][ud])/w : a;
  };

  std::vector<Ev> evs;
  TH1D hOcc("hOcc", "HTOF hits of events with the selected beam particle;HTOF segment;Counts",
            NumOfSegHTOF, -0.5, NumOfSegHTOF - 0.5);
  // selection plots: all BHT entries (window around kPeakNominal), and the HTOF
  // time of the beam segment hit (window around its peak)
  TH1D hSelT("hSelT", "BHT entries;t_{BHT} - t_{BH2} [ns];Counts", 400, kPeakNominal - 10., kPeakNominal + 10.);
  TH1D hSelH("hSelH", "HTOF hit in the beam segment;t_{HTOF} - t_{BH2} [ns];Counts", 400, -10., 10.);
  {
    TFile f(htofFile);
    auto t = static_cast<TTree*>(f.Get("btof"));
    TTreeReader r(t);
    TTreeReaderValue<UInt_t> evn(r, "event_number");
    TTreeReaderValue<std::vector<Double_t>> tp(r, "trig_pat");
    TTreeReaderValue<std::vector<Int_t>> s1(r, "bhtSeg"), s2(r, "bh2Seg"), hs(r, "htofSeg");
    TTreeReaderValue<std::vector<Float_t>> ctU(r, "bhtCTU"), ctD(r, "bhtCTD"), ct0(r, "bh2CTime0"),
      b2u(r, "bh2CTU"), b2d(r, "bh2CTD"), tu(r, "htofTU"), td(r, "htofTD"), au(r, "htofDeU"), ad(r, "htofDeD");
    while (r.Next()) {
      Bool_t C = false;
      for (auto x : *tp) if (Int_t(x) == kTrigC) C = true;
      Int_t nk = 0, np = 0, iK = -1, iP = -1;
      for (std::size_t i = 0; i < s1->size(); ++i) {
        const Double_t b = 0.5*(ctU->at(i) + ctD->at(i)) - ct0->at(0);
        hSelT.Fill(b);
        if (TMath::Abs(b - kPeakNominal) < kKWin) { ++nk; iK = i; }
        if (C && TMath::Abs(b) < kPiWin) { ++np; iP = i; }
      }
      Bool_t isK;
      Int_t i;
      if (nk == 1 && np == 0) { isK = true; i = iK; }
      else if (np == 1 && nk == 0) { isK = false; i = iP; }
      else continue;
      if (isK) for (auto x : *hs) hOcc.Fill(x);
      Int_t nh = 0, j0 = -1;
      for (std::size_t j = 0; j < hs->size(); ++j)
        if (hs->at(j) >= h0 && hs->at(j) <= h1) { ++nh; j0 = j; }
      if (nh != 1) continue;
      const Int_t sh = hs->at(j0);
      Ev e;
      e.isK = isK; e.sT = s1->at(i); e.sB = s2->at(0); e.sH = sh;
      e.tT = 0.5*(ctU->at(i) + ctD->at(i)); e.tB = ct0->at(0);
      e.tHU = tCorr(sh, 0, tu->at(j0)); e.tHD = tCorr(sh, 1, td->at(j0));
      e.deU = deN(sh, 0, au->at(j0)); e.deD = deN(sh, 1, ad->at(j0));
      e.xB = 0.5*(b2u->at(0) - b2d->at(0));
      auto it = k18.find(*evn);
      e.hasK18 = it != k18.end();
      e.delta = e.hasK18 ? it->second.delta : 0.f;
      e.yB = e.hasK18 ? it->second.yB : -9999.f;
      e.tH = 0.5*(e.tHU + e.tHD);
      if (TMath::IsNaN(e.tH) || TMath::IsNaN(e.tB) || TMath::IsNaN(e.tT)) continue;
      if (isK) hSelH.Fill(e.tH - e.tB);
      evs.push_back(e);
    }
  }
  // HTOF time window per segment (kaons)
  std::map<Int_t, Double_t> hPeak;
  for (Int_t s = h0; s <= h1; ++s) {
    TH1D h(Form("hp%d", s), "", 400, -20., 20.);
    for (auto& e : evs) if (e.isK && e.sH == s) h.Fill(e.tH - e.tB);
    Double_t m, sg;
    if (PeakFit(&h, m, sg)) hPeak[s] = m;
  }
  {
    std::vector<Ev> keep;
    for (auto& e : evs)
      if (hPeak.count(e.sH) && TMath::Abs(e.tH - e.tB - hPeak[e.sH]) < kHWin) keep.push_back(e);
    evs.swap(keep);
  }
  Long64_t nK = 0, nP = 0, nK18 = 0;
  for (auto& e : evs) { (e.isK ? nK : nP)++; if (e.isK && e.hasK18) ++nK18; }
  printf("%lld kaon, %lld TRIG-C pion events with one HTOF hit in seg %d-%d (%lld kaons with K18)\n",
         nK, nP, h0, h1, nK18);

  // HTOF walk per segment
  FILE* fo = fopen(Form("%s.txt", out), "w");
  fprintf(fo, "# HTOF beam-through segments %d-%d: %lld kaon, %lld TRIG-C pion events\n", h0, h1, nK, nP);
  fprintf(fo, "#HTOF seg\tnK\tnPi\tp0\tp1\tp2\td(K-pi)\tkaon peak HTOF-BH2 before\tafter walk\tsigma after\n");
  std::map<Int_t, std::array<Double_t, 3>> walk;
  std::vector<TH2D*> hW;
  for (Int_t s = h0; s <= h1; ++s) {
    std::vector<Ev*> v;
    Long64_t nk = 0, np = 0;
    for (auto& e : evs) if (e.sH == s) { v.push_back(&e); (e.isK ? nk : np)++; }
    if (nk < 500) continue;
    std::vector<Char_t> use(v.size(), 1);
    auto res = [&](const Ev& e, const Double_t* x) {
      return 0.5*(e.tHU + e.tHD) - e.tB - x[0] - (e.isK ? x[1] : 0.)
        - 0.5*x[2]*(Inv(e.deU, x[3]) + Inv(e.deD, x[3]));
    };
    auto chi2 = [&](const Double_t* x) {
      Double_t sum = 0;
      for (std::size_t i = 0; i < v.size(); ++i) if (use[i]) { const Double_t q = res(*v[i], x); sum += q*q; }
      return sum;
    };
    std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    ROOT::Math::Functor fn(chi2, 4);
    m->SetFunction(fn); m->SetPrintLevel(-1); m->SetMaxFunctionCalls(20000);
    m->SetVariable(0, "c", hPeak[s] - 0.5, 0.01);
    m->SetVariable(1, "d", np > 100 ? 0.5 : 0., 0.01);
    if (np <= 100) m->FixVariable(1);
    m->SetLimitedVariable(2, "p0", 0.5, 0.02, 0., 10.);
    m->SetLimitedVariable(3, "p1", -0.2, 0.02, -3., 0.15);
    const Double_t cuts[4] = {2.0, 1.5, 1.2, 1.0};
    for (Int_t pass = 0; pass < 4; ++pass) {
      m->Minimize();
      for (std::size_t i = 0; i < v.size(); ++i) use[i] = TMath::Abs(res(*v[i], m->X())) < cuts[pass];
    }
    const Double_t* x = m->X();
    Double_t mc = 0;
    for (auto* e : v) mc += 0.5*x[2]*(Inv(e->deU, x[3]) + Inv(e->deD, x[3]));
    mc /= v.size();
    walk[s] = {x[2], x[3], mc};
    TH1D hb("hb", "", 400, -20., 20.), ha("ha", "", 400, -20., 20.);
    auto* h2 = new TH2D(Form("hW%d", s), Form("HTOF seg %d, selected beam particle;dE (U+D)/2;t_{HTOF} - t_{BH2} [ns]", s),
                        40, 0., 4., 160, -4., 4.);
    for (auto* e : v) {
      const Double_t corr = 0.5*x[2]*(Inv(e->deU, x[3]) + Inv(e->deD, x[3])) - mc;
      if (e->isK) { hb.Fill(e->tH - e->tB); ha.Fill(e->tH - corr - e->tB); }
      e->tH -= corr;
      if (e->isK) h2->Fill(0.5*(e->deU + e->deD), e->tH - e->tB - hPeak[s]);
    }
    hW.push_back(h2);
    Double_t mb, sb, ma, sa;
    PeakFit(&hb, mb, sb); PeakFit(&ha, ma, sa);
    fprintf(fo, "%d\t%lld\t%lld\t%.5f\t%.5f\t%.5f\t%.4f\t%.4f\t%.4f\t%.4f\n", s, nk, np,
            x[2], x[3], mc, x[1], mb, ma, sa);
  }
  fclose(fo);
  // HDPHC rows for the HTOF segments (Type 1: ct = t - p0/sqrt|dE - p1| + p2, per side)
  {
    std::ofstream o(Form("%s_HTOF_HDPHC", out));
    o << "# HTOF walk of the beam-through segments (htof-three.cc); dE = (ADC - ped)/(MIP - ped) of "
      << htofPrm << "\n";
    for (auto& w : walk)
      for (Int_t ud = 0; ud < 2; ++ud)
        o << Form("%d\t0\t%d\t%d\t1\t3\t%.10g\t%.10g\t%.10g\n", DetIdHTOF, w.first, ud,
                  w.second[0], w.second[1], w.second[2]);
  }

  // residuals a, b with segment-pair means removed (kaons, segments with walk)
  std::vector<const Ev*> kv;
  for (auto& e : evs) if (e.isK && walk.count(e.sH)) kv.push_back(&e);
  std::map<Int_t, std::pair<Double_t, Long64_t>> ma, mb;
  for (auto* e : kv) {
    auto& p = ma[e->sT*100 + e->sB]; p.first += e->tB - e->tT; ++p.second;
    auto& q = mb[e->sH*100 + e->sB]; q.first += e->tH - e->tB; ++q.second;
  }
  std::vector<Double_t> A, B, D;
  std::vector<const Ev*> kv2;
  for (auto* e : kv) {
    const auto& p = ma[e->sT*100 + e->sB];
    const auto& q = mb[e->sH*100 + e->sB];
    if (p.second < 30 || q.second < 30) continue;
    A.push_back(e->tB - e->tT - p.first/p.second);
    B.push_back(e->tH - e->tB - q.first/q.second);
    D.push_back(e->delta);
    kv2.push_back(e);
  }
  Double_t va, vb, cab; Long64_t n;
  Core2(A, B, va, vb, cab, n);
  FILE* fr = fopen(Form("%s.txt", out), "a");
  // HTOF - BHT = a + b on the same events: var = var(a) + var(b) + 2 cov, so
  // sigma_BH2^2 = [var(a) + var(b) - var(a + b)]/2 = -cov (the three pair widths)
  const Double_t vc = va + vb + 2.*cab;
  fprintf(fr, "# three counters, kaons (n %lld): sigma(BH2-BHT) %.4f sigma(HTOF-BH2) %.4f cov %.6f sigma(HTOF-BHT) %.4f\n",
          n, TMath::Sqrt(va), TMath::Sqrt(vb), cab, TMath::Sqrt(vc));
  if (cab < 0)
    fprintf(fr, "# pair widths -> sigma_BH2 %.4f sigma_BHT %.4f sigma_HTOF %.4f\n",
            TMath::Sqrt(-cab), TMath::Sqrt(va + cab), TMath::Sqrt(vb + cab));
  printf("kaons n %lld: sigma(BH2-BHT) %.4f, sigma(HTOF-BH2) %.4f, cov %.6f -> sigma_BH2 (no momentum) %.4f\n",
         n, TMath::Sqrt(va), TMath::Sqrt(vb), cab, cab < 0 ? TMath::Sqrt(-cab) : -1.);
  // momentum: slopes of a, b against delta (kaons with K18, within the cores)
  Double_t ka = 0, kb = 0, sd = 0, ka_e = 0, kb_e = 0;
  TProfile pa("pa", "BH2 - BHT vs #delta;#delta = dp/p_{0};t_{BH2} - t_{BHT} [ns]", 40, -0.03, 0.03);
  TProfile pb("pb", "HTOF - BH2 vs #delta;#delta = dp/p_{0};t_{HTOF} - t_{BH2} [ns]", 40, -0.03, 0.03);
  TH1D hd("hd", "beam momentum (kaons);#delta = dp/p_{0};Counts", 120, -0.03, 0.03);
  std::vector<Double_t> A2, B2;
  Bool_t haveP = false;
  {
    std::vector<Double_t> a, b, d;
    for (std::size_t i = 0; i < A.size(); ++i)
      if (kv2[i]->hasK18 && TMath::Abs(A[i]) < 3*TMath::Sqrt(va) && TMath::Abs(B[i]) < 3*TMath::Sqrt(vb)) {
        a.push_back(A[i]); b.push_back(B[i]); d.push_back(D[i]);
      }
    if (a.size() > 1000) {
      haveP = true;
      // median-centred delta, outliers out
      std::vector<Double_t> ds = d;
      std::sort(ds.begin(), ds.end());
      const Double_t d0 = ds[ds.size()/2];
      Double_t sdd = 0, sad = 0, sbd = 0, sa = 0, sb = 0, s0 = 0;
      for (std::size_t i = 0; i < a.size(); ++i) {
        const Double_t x = d[i] - d0;
        if (TMath::Abs(x) > 0.03) continue;
        sdd += x*x; sad += a[i]*x; sbd += b[i]*x; sa += a[i]; sb += b[i]; ++s0;
        pa.Fill(d[i], a[i]); pb.Fill(d[i], b[i]); hd.Fill(d[i]);
      }
      const Double_t vd = sdd/s0;
      ka = (sad/s0)/vd; kb = (sbd/s0)/vd;
      sd = TMath::Sqrt(vd);
      ka_e = TMath::Sqrt(va)/TMath::Sqrt(s0*vd); kb_e = TMath::Sqrt(vb)/TMath::Sqrt(s0*vd);
      for (std::size_t i = 0; i < A.size(); ++i)
        if (kv2[i]->hasK18 && TMath::Abs(D[i] - d0) < 0.03) {
          A2.push_back(A[i] - ka*(D[i] - d0)); B2.push_back(B[i] - kb*(D[i] - d0));
        }
    }
  }
  Double_t s2 = -1, sT = -1, sH = -1, sP = -1;
  if (haveP) {
    Double_t va2, vb2, cab2; Long64_t n2;
    Core2(A2, B2, va2, vb2, cab2, n2);
    sP = TMath::Abs(ka)*sd;
    if (cab2 < 0) { s2 = TMath::Sqrt(-cab2); sT = TMath::Sqrt(va2 + cab2); sH = TMath::Sqrt(vb2 + cab2); }
    fprintf(fr, "# momentum: sigma(delta) %.5f, slope a %.3f +- %.3f ns, slope b %.3f +- %.3f ns (b/a %.3f)\n",
            sd, ka, ka_e, kb, kb_e, ka != 0 ? kb/ka : 0.);
    fprintf(fr, "# momentum spread in btof (BHT-BH2): %.4f ns\n", sP);
    fprintf(fr, "# after removing it (n %lld): sigma(BH2-BHT) %.4f sigma(HTOF-BH2) %.4f cov %.6f\n",
            n2, TMath::Sqrt(va2), TMath::Sqrt(vb2), cab2);
    fprintf(fr, "# sigma_BH2 %.4f  sigma_BHT %.4f  sigma_HTOF %.4f\n", s2, sT, sH);
    printf("momentum: sigma(delta) %.5f, slope a %.3f, b %.3f ns -> %.4f ns in btof\n", sd, ka, kb, sP);
    printf("after: n %lld sigma(BH2-BHT) %.4f sigma(HTOF-BH2) %.4f cov %.6f -> BH2 %.4f BHT %.4f HTOF %.4f\n",
           n2, TMath::Sqrt(va2), TMath::Sqrt(vb2), cab2, s2, sT, sH);
  }
  // BH2 with the track position
  TGraph gY;
  std::vector<TH2D*> hY;
  {
    std::map<Int_t, std::vector<const Ev*>> bySeg;
    for (auto& e : evs) if (e.hasK18 && e.yB > -9000) bySeg[e.sB].push_back(&e);
    fprintf(fr, "# BH2 (ctU - ctD)/2 vs track y at BH2: seg n slope[ns/mm] sigma(rest)\n");
    Double_t sw = 0, ss = 0;
    for (auto& kvp : bySeg) {
      if (kvp.second.size() < 2000) continue;
      auto* h = new TH2D(Form("hY%d", kvp.first), Form("BH2 seg %d;y at BH2 (K18 track) [mm];(ctU - ctD)/2 [ns]", kvp.first),
                         60, -30., 30., 200, -1.5, 1.5);
      for (auto* e : kvp.second) h->Fill(e->yB, e->xB);
      // y0 = centre of the beam spot
      TF1 f1("f1", "pol1", -20., 20.);
      TProfile* p = h->ProfileX();
      p->Fit(&f1, "Q0R");
      TH1D hr("hr", "", 300, -1.5, 1.5);
      for (auto* e : kvp.second) if (TMath::Abs(e->yB) < 20.) hr.Fill(e->xB - f1.Eval(e->yB));
      Double_t m0, sg;
      PeakFit(&hr, m0, sg, 0.25);
      for (Int_t it = 0; it < 2; ++it) {
        TF1 g("g", "gaus", m0 - 2*sg, m0 + 2*sg); g.SetParameters(hr.GetMaximum(), m0, sg);
        hr.Fit(&g, "Q0R"); m0 = g.GetParameter(1); sg = TMath::Abs(g.GetParameter(2));
      }
      fprintf(fr, "#BH2\t%d\t%zu\t%.5f\t%.4f\n", kvp.first, kvp.second.size(), f1.GetParameter(1), sg);
      gY.SetPoint(gY.GetN(), kvp.first, sg);
      sw += kvp.second.size(); ss += kvp.second.size()*sg;
      hY.push_back(h);
    }
    if (sw > 0) {
      fprintf(fr, "# BH2 mean-time resolution from U - D with the track position: %.4f ns\n", ss/sw);
      printf("BH2 from U - D with the track y: %.4f ns\n", ss/sw);
    }
  }
  fclose(fr);

  // PDF
  gStyle->SetOptStat(0);
  TCanvas c("c", "", 800, 800);
  c.SetCanvasSize(800, 800);
  TString pages; Int_t ip = 0;
  auto print = [&]() { const TString eps = Form("%s_p%d.eps", out, ip++); c.Print(eps); pages += " " + eps; };
  c.SetLeftMargin(0.13);
  hOcc.SetFillColor(kAzure-9); hOcc.Draw("hist"); print();
  {
    // selection windows (red lines)
    Double_t hp0 = 0.;
    for (auto& kvp : hPeak) { hp0 = kvp.second; break; }
    for (auto* hp : {&hSelT, &hSelH}) {
      const Double_t c0 = hp == &hSelT ? kPeakNominal : hp0;
      const Double_t w = hp == &hSelT ? kKWin : kHWin;
      c.SetLogy();
      hp->SetMinimum(0.5); hp->SetMaximum(5.*hp->GetMaximum());
      hp->Draw("hist");
      TLine l; l.SetLineColor(kRed); l.SetLineWidth(2); l.SetLineStyle(2);
      l.DrawLine(c0 - w, 0.5, c0 - w, hp->GetMaximum()); l.DrawLine(c0 + w, 0.5, c0 + w, hp->GetMaximum());
      print();
      c.SetLogy(0);
    }
  }
  {
    // pair time differences, segment-pair means removed
    TH1D ha("ha", "BH2 - BHT;t_{BH2} - t_{BHT} [ns];Counts", 160, -1.2, 1.2);
    TH1D hb2("hb2", "HTOF - BH2;t_{HTOF} - t_{BH2} [ns];Counts", 160, -1.2, 1.2);
    TH1D hc2("hc2", "HTOF - BHT;t_{HTOF} - t_{BHT} [ns];Counts", 160, -1.2, 1.2);
    for (std::size_t i = 0; i < A.size(); ++i) { ha.Fill(A[i]); hb2.Fill(B[i]); hc2.Fill(A[i] + B[i]); }
    for (auto* hp : {&ha, &hb2, &hc2}) {
      const Double_t sg = TMath::Sqrt(hp == &ha ? va : hp == &hb2 ? vb : va + vb + 2.*cab);
      hp->SetMaximum(1.3*hp->GetMaximum()); // room for the label
      hp->Draw("hist");
      TF1 g("g", "gaus", -kTrunc*sg, kTrunc*sg);
      g.SetParameters(hp->GetMaximum(), 0., sg); hp->Fit(&g, "Q0R");
      g.SetLineColor(kRed); g.DrawCopy("same");
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.04);
      tx.DrawLatex(0.16, 0.85, Form("#sigma = %.3f ns", sg));
      print();
    }
  }
  c.SetRightMargin(0.14);
  for (auto* h : hW) {
    c.SetLogz(); h->Draw("colz");
    TProfile* p = h->ProfileX(Form("%s_p", h->GetName()), 1, -1);
    p->SetMarkerStyle(20); p->SetMarkerSize(0.5); p->SetMarkerColor(kRed); p->SetLineColor(kRed);
    p->Draw("same"); print();
  }
  c.SetLogz(0);
  if (haveP) {
    hd.Draw(); print();
    for (TProfile* p : {&pa, &pb}) {
      p->SetMarkerStyle(20); p->SetMarkerSize(0.6); p->SetMinimum(-0.4); p->SetMaximum(0.4); p->Draw();
      TF1 l("l", "pol1", -0.02, 0.02); p->Fit(&l, "Q0R"); l.SetLineColor(kRed); l.DrawCopy("same");
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.04);
      tx.DrawLatex(0.16, 0.85, Form("slope %.2f ns", l.GetParameter(1)));
      print();
    }
  }
  for (auto* h : hY) { c.SetLogz(); h->Draw("colz"); print(); }
  c.SetLogz(0);
  {
    TH2D hab("hab", "selected beam particle;t_{BH2} - t_{BHT} [ns];t_{HTOF} - t_{BH2} [ns]", 100, -1., 1., 100, -1.5, 1.5);
    for (std::size_t i = 0; i < A.size(); ++i) hab.Fill(A[i], B[i]);
    c.SetLogz(); hab.Draw("colz");
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.035);
    tx.DrawLatex(0.15, 0.92, haveP ? Form("BH2 %.3f, BHT %.3f, HTOF %.3f ns; momentum in btof %.3f ns", s2, sT, sH, sP)
                                   : Form("cov %.5f", cab));
    print();
  }
  gSystem->Exec(Form("gs -q -dNOPAUSE -dBATCH -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=%s.pdf%s && rm -f%s",
                     out, pages.Data(), pages.Data()));
}
