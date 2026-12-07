// Run-by-run summary of btof-runcheck.cc outputs (one .chk file per run):
// TRIG-C on-time pion peak, kaon peak (all segments) and the RMS of the
// per-segment kaon peaks vs run, before (gray) and after (red) the BHT
// offsets. Runs used in the fit (fitList) filled, the others open.
// Last page (BH2 is the reference): BH2 MeanTime and CTime0 peaks relative to
// the trigger, and the BHT CMeanTime peak of the kaons, vs run (before).
// Run:
//   root -l -b -q 'btof-runsummary.cc+("chk", "fit_runs.txt", "btof_runs")'
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <fstream>
#include <set>
#include <sstream>
#include <string>

void btof_runsummary(const char* dir, const char* fitList, const char* outBase)
{
  std::set<Int_t> fit;
  {
    std::ifstream in(fitList);
    std::string f;
    while (in >> f) {
      const auto p = f.find("run0");
      if (p != std::string::npos) fit.insert(std::stoi(f.substr(p + 3, 5)));
    }
  }
  // [quantity][before/after][fit/other]
  TGraphErrors g[3][2][2];
  TGraphErrors gMt, gCt0, gBht;
  TString list = gSystem->GetFromPipe(Form("ls %s/run0*.chk", dir));
  std::istringstream ls(list.Data());
  std::string fn;
  while (ls >> fn) {
    std::ifstream in(fn);
    Int_t run; in >> run;
    const Int_t o = fit.count(run) ? 0 : 1;
    for (Int_t a = 0; a < 2; ++a) {
      Double_t mean, rms, km, ks, pm, pe, ps, npi; Int_t n;
      in >> mean >> rms >> n >> km >> ks >> pm >> pe >> ps >> npi;
      if (pm > -50) { auto& gg = g[0][a][o]; gg.SetPoint(gg.GetN(), run, pm); gg.SetPointError(gg.GetN()-1, 0, pe); }
      { auto& gg = g[1][a][o]; gg.SetPoint(gg.GetN(), run, km); }
      { auto& gg = g[2][a][o]; gg.SetPoint(gg.GetN(), run, rms); }
    }
    Double_t mt, ct0, bht;
    if (in >> mt >> ct0 >> bht) {
      gMt.SetPoint(gMt.GetN(), run, mt);
      gCt0.SetPoint(gCt0.GetN(), run, ct0);
      gBht.SetPoint(gBht.GetN(), run, bht);
    }
  }
  gStyle->SetOptStat(0);
  TCanvas c("c", "", 800, 800);
  c.SetCanvasSize(800, 800);
  c.SetLeftMargin(0.13); c.SetRightMargin(0.05);
  TString pages;
  Int_t ip = 0;
  auto print = [&]() {
    const TString eps = Form("%s_p%d.eps", outBase, ip++);
    c.Print(eps);
    pages += " " + eps;
  };
  const char* title[3] = {"TRIG-C on-time pion peak;run;peak [ns]",
                          "kaon peak (all BHT segments);run;peak [ns]",
                          "RMS of the kaon peak over BHT segments;run;RMS [ns]"};
  const Double_t lo[3] = {-1.5, -6.5, 0.}, hi[3] = {1.5, -3.5, 0.3};
  for (Int_t q = 0; q < 3; ++q) {
    TH2D fr(Form("fr%d", q), title[q], 10, 2250, 2810, 10, lo[q], hi[q]);
    fr.Draw();
    if (q == 0) { TLine l; l.SetLineStyle(2); l.DrawLine(2250, 0, 2810, 0); }
    const Int_t col[2] = {kGray+1, kRed}, mk[2] = {20, 24};
    for (Int_t a = 0; a < 2; ++a)
      for (Int_t o = 0; o < 2; ++o) {
        auto& gg = g[q][a][o];
        gg.SetMarkerStyle(mk[o]); gg.SetMarkerSize(0.6);
        gg.SetMarkerColor(col[a]); gg.SetLineColor(col[a]);
        if (gg.GetN()) gg.Draw("P");
      }
    TLegend l(0.15, 0.78, 0.6, 0.88);
    l.AddEntry(&g[q][0][0], "before", "p");
    l.AddEntry(&g[q][1][0], "after, fit runs", "p");
    l.AddEntry(&g[q][1][1], "after, other runs", "p");
    l.Draw();
    print();
  }
  if (gMt.GetN()) {
    Double_t bhtMean = 0;
    for (Int_t i = 0; i < gBht.GetN(); ++i) bhtMean += gBht.GetY()[i];
    bhtMean /= gBht.GetN();
    TH2D fr("frT", Form("times vs trigger (BHT kaon minus %.1f ns);run;peak [ns]", bhtMean),
            10, 2250, 2810, 10, -1.5, 1.5);
    fr.Draw();
    for (Int_t i = 0; i < gBht.GetN(); ++i) gBht.GetY()[i] -= bhtMean;
    gMt.SetMarkerStyle(20); gMt.SetMarkerSize(0.6); gMt.SetMarkerColor(kBlue); gMt.Draw("P");
    gCt0.SetMarkerStyle(24); gCt0.SetMarkerSize(0.6); gCt0.SetMarkerColor(kGreen+2); gCt0.Draw("P");
    gBht.SetMarkerStyle(20); gBht.SetMarkerSize(0.6); gBht.SetMarkerColor(kRed); gBht.Draw("P");
    TLegend l(0.15, 0.78, 0.6, 0.88);
    l.AddEntry(&gMt, "BH2 MeanTime", "p");
    l.AddEntry(&gCt0, "BH2 CTime0", "p");
    l.AddEntry(&gBht, "BHT CMeanTime (kaons)", "p");
    l.Draw();
    print();
  }
  gSystem->Exec(Form("gs -q -dNOPAUSE -dBATCH -dEPSCrop -sDEVICE=pdfwrite"
                     " -sOutputFile=%s.pdf%s && rm -f%s", outBase, pages.Data(), pages.Data()));
}
