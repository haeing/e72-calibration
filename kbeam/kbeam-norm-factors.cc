// K-beam normalization factors from K-beam-trigger events (bin/K18Tracking output,
// tree k18, with the btofAll branches of usr/UserK18Tracking.cc).
//   f_K   : true-K fraction of K-beam triggers (a K-timed BHT x BH2 combination,
//           btofAll within n sigma of the K peak fitted in this run, BH2
//           MeanTime in T0_Time; the peak moves between runs, e.g. -5.47 ns
//           in 2448 and -5.74 ns in 2454, so it is not fixed)
//   e_BLC : BLC beam-track selection efficiency for true K
//           (1 BLC track, matched to a good BH2 hit, exactly 1 good BH2 hit)
//   f_K*e_BLC : tracked-K fraction per K-beam trigger
//   p_trk : K purity of the tracked sample
// Run:
//   root -l -b -q -e ".L kbeam-norm-factors.cc+" -e "kbeam_norm_factors(\"run02448_K18Tracking.root\",16)"
//   trigSeg: TriggerFlag segment of the K-beam trigger (19 = TRIG-D-PS from
//   run 2454; 16 = TRIG-A-PS in run 2448)
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <TString.h>
#include <TH1D.h>
#include <TF1.h>

namespace {
void Ratio(const char* name, Double_t n, Double_t d)
{
  const Double_t r = d > 0 ? n/d : 0.;
  printf("  %-34s %9.0f / %9.0f = %.4f +- %.4f\n", name, n, d, r,
         d > 0 ? TMath::Sqrt(r*(1-r)/d) : 0.);
}
}

void kbeam_norm_factors(const char* file, Int_t trigSeg = 19)
{
  TFile in(file);
  auto t = static_cast<TTree*>(in.Get("k18"));
  const TString trig = Form("Sum$(trig_pat==%d)>0", trigSeg);
  const TString t0   = "abs(btofBh2MeanTime)<5";
  const TString trk  = "ntK18==1&&bh2Match[0]&&nhBh2Good==1";
  const Double_t nTrig = t->GetEntries(trig);
  printf("%s  trigSeg %d  N_trig %.0f\n", file, trigSeg, nTrig);
  TH1D hk("hk", "", 300, -9., -3.);
  t->Draw("btofAll>>hk", trig + "&&" + t0, "goff");
  const Int_t ib = hk.GetMaximumBin();
  hk.Fit("gaus", "Q0", "", hk.GetBinCenter(ib)-0.6, hk.GetBinCenter(ib)+0.6);
  const Double_t kPeak = hk.GetFunction("gaus")->GetParameter(1);
  const Double_t kSig  = hk.GetFunction("gaus")->GetParameter(2);
  printf(" K peak %.3f ns, sigma %.3f ns\n", kPeak, kSig);
  for (Double_t nsig : {3., 4., 6.}) {
    const Double_t win = nsig*kSig;
    const TString k = Form("Sum$(abs(btofAll-(%g))<%g&&%s)>0", kPeak, win, t0.Data());
    const Double_t nK    = t->GetEntries(trig + "&&" + k);
    const Double_t nTrk  = t->GetEntries(trig + "&&" + trk);
    const Double_t nKTrk = t->GetEntries(trig + "&&" + k + "&&" + trk);
    printf(" K window %.0f sigma: |btof-(%.3f)| < %.3f ns\n", nsig, kPeak, win);
    Ratio("f_K", nK, nTrig);
    Ratio("e_BLC", nKTrk, nK);
    Ratio("f_K*e_BLC", nKTrk, nTrig);
    Ratio("p_trk", nKTrk, nTrk);
  }
}
