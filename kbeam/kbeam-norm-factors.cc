// K-beam normalization factors from K-beam-trigger events (bin/K18Tracking output,
// tree k18, with the btofAll branches of usr/UserK18Tracking.cc).
//   f_K   : true-K fraction of K-beam triggers. True K = at least one BHT x BH2
//           combination with btofAll within n sigma of the K peak fitted in this
//           run and BH2 MeanTime in T0_Time (the peak moves between runs, e.g.
//           -5.47 ns in 2448 and -5.74 ns in 2454, so it is not fixed).
//   e_BLC : BLC beam-track efficiency for a true K = at least one BLC track
//           (rkStatusBeam = 1) whose RK position at BH2 is within |dx| < dxWin
//           of the center of a BH2 segment that made a K-timed combination and
//           |y| < 50 mm. No requirement on the number of BLC tracks or BH2 hits.
//   e_BLC(tight) : previous selection, for comparison: exactly 1 BLC track,
//           matched (|dx| < 8 mm) to the nearest good BH2 hit, exactly 1 good
//           BH2 hit.
// BH2 segment centers: include/BH2SegmentGeometry.hh of the analyzer (same table
// as usr/UserK18Tracking.cc); add the analyzer include directory to the path.
// Run:
//   root -l -b -q -e 'gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")' \
//     -e ".L kbeam-norm-factors.cc+" -e "kbeam_norm_factors(\"run02448_K18Tracking.root\",16)"
//   trigSeg: TriggerFlag segment of the K-beam trigger (19 = TRIG-D-PS from
//   run 2454; 16 = TRIG-A-PS in run 2448)
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <TString.h>
#include <TH1D.h>
#include <TF1.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <cstdio>
#include <set>
#include <vector>

#include "BH2SegmentGeometry.hh"

namespace {
// xBh2, yBh2 are global; DCGEO BH2 is at x = y = 0, so they are also relative
// to the BH2 center as bh2seg::kCenter.
const Double_t kBh2YHalf  = 50.;
const Double_t kT0Half    = 5.;  // USER T0_Time
const Double_t kNSig[3]   = {3., 4., 6.};
const Double_t kDxWin[3]  = {8., 12., 20.};

void Ratio(const char* name, Double_t n, Double_t d)
{
  const Double_t r = d > 0 ? n/d : 0.;
  printf("  %-26s %9.0f / %9.0f = %.4f +- %.4f\n", name, n, d, r,
         d > 0 ? TMath::Sqrt(r*(1-r)/d) : 0.);
}
}

void kbeam_norm_factors(const char* file, Int_t trigSeg = 19)
{
  TFile in(file);
  auto t = static_cast<TTree*>(in.Get("k18"));

  // K btof peak of this run
  const TString trig = Form("Sum$(trig_pat==%d)>0", trigSeg);
  TH1D hk("hk", "", 300, -9., -3.);
  t->Draw("btofAll>>hk", trig + Form("&&abs(btofBh2MeanTime)<%g", kT0Half), "goff");
  const Int_t ib = hk.GetMaximumBin();
  hk.Fit("gaus", "Q0", "", hk.GetBinCenter(ib)-0.6, hk.GetBinCenter(ib)+0.6);
  const Double_t kPeak = hk.GetFunction("gaus")->GetParameter(1);
  const Double_t kSig  = hk.GetFunction("gaus")->GetParameter(2);

  TTreeReader r(t);
  TTreeReaderValue<std::vector<Double_t>> trigPat(r, "trig_pat");
  TTreeReaderValue<std::vector<Double_t>> btof(r, "btofAll");
  TTreeReaderValue<std::vector<Int_t>>    btofBh2Seg(r, "btofBh2Seg");
  TTreeReaderValue<std::vector<Double_t>> btofBh2Mt(r, "btofBh2MeanTime");
  TTreeReaderValue<Int_t>                 ntK18(r, "ntK18");
  TTreeReaderValue<Int_t>                 nhBh2Good(r, "nhBh2Good");
  TTreeReaderValue<std::vector<Int_t>>    rkStatus(r, "rkStatusBeam");
  TTreeReaderValue<std::vector<Double_t>> xBh2(r, "xBh2");
  TTreeReaderValue<std::vector<Double_t>> yBh2(r, "yBh2");
  TTreeReaderValue<std::vector<Int_t>>    bh2Match(r, "bh2Match");

  Double_t nTrig = 0;
  Double_t nK[3] = {}, nKTight[3] = {}, nKMatch[3][3] = {};
  while (r.Next()) {
    Bool_t isTrig = false;
    for (auto s : *trigPat) if (Int_t(s) == trigSeg) { isTrig = true; break; }
    if (!isTrig) continue;
    ++nTrig;
    const Bool_t tight = (*ntK18 == 1 && !bh2Match->empty() && bh2Match->at(0) == 1
                          && *nhBh2Good == 1);
    for (Int_t iw = 0; iw < 3; ++iw) {
      const Double_t win = kNSig[iw]*kSig;
      std::set<Int_t> kSegs; // BH2 segments of K-timed combinations
      for (std::size_t i = 0; i < btof->size(); ++i) {
        if (TMath::Abs(btof->at(i) - kPeak) < win
            && TMath::Abs(btofBh2Mt->at(i)) < kT0Half)
          kSegs.insert(btofBh2Seg->at(i));
      }
      if (kSegs.empty()) continue;
      ++nK[iw];
      if (tight) ++nKTight[iw];
      for (Int_t id = 0; id < 3; ++id) {
        Bool_t match = false;
        for (std::size_t it = 0; it < rkStatus->size() && !match; ++it) {
          if (rkStatus->at(it) != 1 || TMath::Abs(yBh2->at(it)) >= kBh2YHalf)
            continue;
          for (auto s : kSegs) {
            if (s < 0 || s >= bh2seg::kNSeg) continue;
            if (TMath::Abs(xBh2->at(it) - bh2seg::CenterX(s)) < kDxWin[id]) {
              match = true; break;
            }
          }
        }
        if (match) ++nKMatch[iw][id];
      }
    }
  }

  printf("%s  trigSeg %d  N_trig %.0f\n", file, trigSeg, nTrig);
  printf(" K peak %.3f ns, sigma %.3f ns\n", kPeak, kSig);
  for (Int_t iw = 0; iw < 3; ++iw) {
    printf(" K window %.0f sigma: |btof-(%.3f)| < %.3f ns\n", kNSig[iw], kPeak,
           kNSig[iw]*kSig);
    Ratio("f_K", nK[iw], nTrig);
    for (Int_t id = 0; id < 3; ++id)
      Ratio(Form("e_BLC (|dx| < %.0f mm)", kDxWin[id]), nKMatch[iw][id], nK[iw]);
    Ratio("e_BLC(tight)", nKTight[iw], nK[iw]);
    Ratio("f_K*e_BLC (12 mm)", nKMatch[iw][1], nTrig);
  }
}
