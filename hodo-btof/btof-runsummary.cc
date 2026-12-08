// Run-by-run summary of btof-runcheck.cc outputs (one .chk file per run):
// TRIG-C on-time pion peak, kaon peak (all segments) and the RMS of the
// per-segment kaon peaks vs run, before (gray) and after (red) the BHT
// offsets. Runs used in the fit (fitList) filled, the others open.
// The beam momentum of the runs (runsTsv, comma-separated list of tables)
// is shown as shaded run ranges.
// Run:
//   root -l -b -q 'btof-runsummary.cc+("chk", "fit_runs.txt", "btof_runs")'
#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGaxis.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TVirtualPad.h>
#include <TSystem.h>
#include <TString.h>
#include <fstream>
#include <map>
#include <set>
#include <vector>
#include <sstream>
#include <string>

void btof_runsummary(const char* dir, const char* fitList, const char* outBase,
                     const char* runsTsv = "/home/had/haein/work/git/e72-calibration/hodo-btof/runs.tsv")
{
  // contiguous run ranges of one beam momentum
  struct Range { Int_t mom, r0, r1; };
  std::vector<Range> ranges;
  {
    std::istringstream files(runsTsv);
    std::string tsv, line;
    while (std::getline(files, tsv, ','))
    for (std::ifstream in(tsv); std::getline(in, line);) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ss(line);
      Int_t run, mom;
      if (!(ss >> run >> mom)) continue;
      // a gap of more than 25 runs (other beam momenta not in the table) starts a new range
      if (!ranges.empty() && ranges.back().mom == mom && run - ranges.back().r1 <= 25) ranges.back().r1 = run;
      else ranges.push_back({mom, run, run});
    }
  }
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
                          "kaon peak RMS over BHT segments;run;RMS [ns]"};
  const Double_t lo[3] = {-1.5, -6.5, 0.}, hi[3] = {1.5, -3.5, 0.3};
  // run axis with the empty runs between the beamtimes cut out: the pieces
  // [w0, w1] (stretched by k) drawn next to each other with a break mark
  // in between: Nov 2025, Apr 2026 (735_8), Nov 2026
  struct Piece { Double_t w0, w1, k; Int_t nd; std::vector<Int_t> hide; Double_t x0; };
  std::vector<Piece> pc = {{2250, 2820, 1., 510, {}, 0}, {3770, 3790, 4., 2, {1, -1}, 0}, {4280, 4600, 0.7, 504, {1, 3}, 0}};
  const Double_t gap = 30.;
  for (size_t i = 0; i < pc.size(); ++i)
    pc[i].x0 = i ? pc[i-1].x0 + pc[i-1].k*(pc[i-1].w1 - pc[i-1].w0) + gap : pc[0].w0;
  const Double_t r0 = pc.front().x0, r1 = pc.back().x0 + pc.back().k*(pc.back().w1 - pc.back().w0);
  auto xmap = [&](Double_t x) {
    size_t i = 0;
    while (i + 1 < pc.size() && x > 0.5*(pc[i].w1 + pc[i+1].w0)) ++i;
    return pc[i].x0 + pc[i].k*(x - pc[i].w0);
  };
  auto remap = [&](TGraphErrors& gg) { for (Int_t i = 0; i < gg.GetN(); ++i) gg.GetX()[i] = xmap(gg.GetX()[i]); };
  for (auto& q : g) for (auto& a : q) for (auto& o : a) remap(o);
  std::map<Int_t, TBox> momBox;
  const std::map<Int_t, const char*> momCol = {{715, "#d6e6f5"}, {735, "#dcefd6"}, {755, "#fbe3c8"}};
  for (auto& kv : momCol) {
    momBox[kv.first].SetFillColor(TColor::GetColor(kv.second));
    momBox[kv.first].SetLineColor(TColor::GetColor(kv.second));
  }
  auto runAxis = [&](TH2D& fr) {
    // hide the frame's own run labels and draw the two pieces
    fr.GetXaxis()->SetLabelSize(0); fr.GetXaxis()->SetTickLength(0);
    const Double_t y0 = fr.GetYaxis()->GetXmin(), y1 = fr.GetYaxis()->GetXmax();
    const Double_t dy = 0.02*(y1 - y0), dx = 0.15*gap;
    TBox box; box.SetFillColor(kWhite); box.SetLineColor(kWhite);
    TLine l;
    for (const auto& p : pc) {
      const Double_t x1 = p.x0 + p.k*(p.w1 - p.w0);
      for (Double_t y : {y0, y1}) {
        TGaxis* g = new TGaxis(p.x0, y, x1, y, p.w0, p.w1, p.nd, Form("%s%s", y == y0 ? "" : "-U", p.nd > 2 ? "" : "N"));
        g->SetLabelFont(fr.GetXaxis()->GetLabelFont()); g->SetLabelSize(0.035);
        g->SetNoExponent();
        // labels hidden next to the break marks and where they would overlap
        for (Int_t h : p.hide) g->ChangeLabel(h, -1, 0.);
        g->Draw();
      }
      if (&p == &pc.back()) break;
      const Double_t xb = x1 + 0.5*gap;  // break mark
      for (Double_t y : {y0, y1}) {
        box.DrawBox(x1 + 0.2*gap, y - dy, x1 + 0.8*gap, y + dy);
        for (Double_t x : {xb - 0.25*gap, xb + 0.25*gap}) l.DrawLine(x - dx, y - dy, x + dx, y + dy);
      }
    }
  };
  for (Int_t q = 0; q < 3; ++q) {
    TH2D fr(Form("fr%d", q), title[q], 10, r0, r1, 10, lo[q], hi[q]);
    fr.Draw();
    for (auto& r : ranges) {
      auto& b = momBox[r.mom];
      b.DrawBox(TMath::Max(r0, xmap(r.r0 - 2.)), lo[q], TMath::Min(r1, xmap(r.r1 + 2.)), hi[q]);
    }
    gPad->RedrawAxis();
    runAxis(fr);
    if (q == 0) { TLine l; l.SetLineStyle(2); l.DrawLine(r0, 0, r1, 0); }
    const Int_t col[2] = {kGray+1, kRed}, mk[2] = {20, 24};
    for (Int_t a = 0; a < 2; ++a)
      for (Int_t o = 0; o < 2; ++o) {
        auto& gg = g[q][a][o];
        gg.SetMarkerStyle(mk[o]); gg.SetMarkerSize(0.6);
        gg.SetMarkerColor(col[a]); gg.SetLineColor(col[a]);
        if (gg.GetN()) gg.Draw("P");
      }
    TLegend l(0.15, 0.76, 0.45, 0.88);
    l.SetFillStyle(0); l.SetBorderSize(0);
    TLegend lm(0.70, 0.76, 0.93, 0.88);  // white, so that the colors stand out
    lm.SetFillColor(kWhite); lm.SetFillStyle(1001); lm.SetBorderSize(0);
    l.AddEntry(&g[q][0][0], "before", "p");
    l.AddEntry(&g[q][1][0], "after, fit runs", "p");
    l.AddEntry(&g[q][1][1], "after, other runs", "p");
    l.Draw();
    for (Int_t m : {715, 735, 755}) lm.AddEntry(&momBox[m], Form("%d MeV/c", m), "f");
    lm.Draw();
    print();
  }
  gSystem->Exec(Form("gs -q -dNOPAUSE -dBATCH -dEPSCrop -sDEVICE=pdfwrite"
                     " -sOutputFile=%s.pdf%s && rm -f%s", outBase, pages.Data(), pages.Data()));
}
