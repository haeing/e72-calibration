// Pad gain parameters (TPCPRM type0 p1, CDeltaE = (adc - p0) * p1) of all 5768 pads: 2025 final (r0 = s5) vs 2026 Nov (s2).
// Pages: (1) 2025 gain map (reference init I5), (2) 2026 gain map (reference init N3 4405-4537), (3) ratio 2026 / 2025 per pad,
// (4) ratio distribution and mean ratio per layer, (5) pads with their own MPV in the last fit (entries >= 200, MPV error < 8,
// as gain-update-iter.py) for 2025 (all25 s4 input) and 2026 (np s1 all20 input), the others took the layer mean,
// (6) gain of every initialization relative to the reference init of its year (mean and rms over pads),
// (7) mean gain p1 per layer: 2025 final (I5), 2026 Nov s1 and final (N3 4405-4537),
// (8) measured MPV vs pad id with the current gains: 2025 (s5, I5 2447 2451 2454 2458) and 2026 Nov (s2, MIP pions 0.35-0.58, 20 runs),
//     pads with entries >= 200 and MPV error < 8, (9) gain p1 vs pad id for both years; dashed lines: layer boundaries.
// Output <out>.{pdf,root}.
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2Poly.h"
#include "TEllipse.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPolyLine.h"
#include "TLegend.h"
#include "TROOT.h"
#include "TStyle.h"
#include "../TPCPadHelper.hh"
#include "../TPCEventDisplayHelper.hh"
namespace gmc {
const std::string P = "/group/had/sks/Users/haein/work/e72/ana/e72/param/TPCPRM/";
std::map<int, double> Gain(const std::string &f)
{
  std::map<int, double> g; std::ifstream in(P + f); std::string l;
  while (std::getline(in, l)) { std::istringstream s(l); int L, R, t; double p0, p1; if (l.empty() || l[0] == '#') continue;
    if (s >> L >> R >> t >> p0 >> p1 && t == 0) g[tpc::GetPadId(L, R)] = p1; }
  return g;
}
std::map<int, bool> Fitted(const std::string &f)
{
  std::map<int, bool> m; std::ifstream in(f); std::string l;
  while (std::getline(in, l)) { if (l.empty() || l[0] == '#') continue; std::istringstream s(l); int id, L, R; double n, mpv, e;
    if (s >> id >> L >> R >> n >> mpv >> e && n >= 200 && e < 8) m[id] = true; }
  return m;
}
TH2Poly *Map(const char *name, const char *title, const std::map<int, double> &v)
{
  TH2Poly *h = tpcdisp::MakeTPCPadMap(name, title);
  for (auto &x : v) h->SetBinContent(x.first + 1, x.second);
  h->GetXaxis()->SetTitle("Z [mm]"); h->GetYaxis()->SetTitle("X [mm]"); h->GetYaxis()->SetTitleOffset(1.3);
  return h;
}
}
void gain_map_compare(const char *out = "/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/gain-map-2025-2026")
{
  gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetNumberContours(255);
  const std::vector<std::pair<std::string, std::string>> i25 = {{"I3a", "TPCParam_e72_run02263_02287"}, {"I3b", "TPCParam_e72_run02290_02388"},
    {"I4", "TPCParam_e72_run02408_02441"}, {"I5", "TPCParam_e72_run02447_02468"}, {"I6", "TPCParam_e72_run02485_02546"}, {"I7a", "TPCParam_e72_run02580_02596"},
    {"I7b", "TPCParam_e72_run02599_02634"}, {"I8", "TPCParam_e72_run02647_02655"}, {"I9", "TPCParam_e72_run02680_02806"}, {"I17", "TPCParam_e72_run03748_03782"}};
  const std::vector<std::pair<std::string, std::string>> i26 = {{"N1", "TPCParam_e72_run04292_04372"}, {"N2", "TPCParam_e72_run04381_04403"},
    {"N3", "TPCParam_e72_run04405_04537"}, {"N4", "TPCParam_e72_run04541_04626"}};
  auto g25 = gmc::Gain("TPCParam_e72_run02447_02468"), g26 = gmc::Gain("TPCParam_e72_run04405_04537");
  auto f25 = gmc::Fitted("/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/mpv-2025/gain-group-all25_s4.txt");
  auto f26 = gmc::Fitted("/home/had/haein/work/git/tpc-calib/physics-runs/result/gain-check/gain-group-np-s1-all20.txt");
  std::map<int, double> ratio, st25, st26;
  for (auto &x : g25) if (g26.count(x.first) && x.second > 0) ratio[x.first] = g26[x.first] / x.second;
  for (auto &x : g25) { st25[x.first] = f25.count(x.first) ? 2 : 1; st26[x.first] = f26.count(x.first) ? 2 : 1; }
  TFile fo(Form("%s.root", out), "RECREATE");
  TCanvas c("c", "", 800, 680); c.SetCanvasSize(800, 680); const TString pdf = Form("%s.pdf", out); c.Print(pdf + "[");
  auto page = [&](TH2Poly *h, double lo, double hi, const char *head) {
    c.Clear(); c.SetMargin(0.13, 0.15, 0.12, 0.05); h->SetMinimum(lo); h->SetMaximum(hi); h->Draw("colz");
    TLegend *lg = new TLegend(0.15, 0.86, 0.80, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetHeader(head); lg->Draw();
    c.Print(pdf); fo.cd(); h->Write(); };
  page(gmc::Map("map_gain_2025", "", g25), 0.6, 2.0, "2025 final gain p1 (I5, r0 = s5)");
  page(gmc::Map("map_gain_2026", "", g26), 0.6, 2.0, "2026 Nov final gain p1 (N3 4405-4537)");
  page(gmc::Map("map_ratio", "", ratio), 0.6, 1.0, "Gain ratio 2026 Nov final (N3) / 2025 (I5 r0)");
  // page 4: ratio distribution + per-layer mean
  TH1D hr("h_ratio", ";Gain ratio 2026 / 2025;Pads", 120, 0.5, 1.1);
  std::vector<double> sl(32, 0), nl(32, 0), ql(32, 0);
  for (auto &x : ratio) { hr.Fill(x.second); const int L = tpc::getLayerID(x.first); sl[L] += x.second; ql[L] += x.second * x.second; nl[L]++; }
  TGraphErrors gl; gl.SetName("g_ratio_layer");
  for (int L = 0; L < 32; ++L) if (nl[L] > 0) { const double m = sl[L] / nl[L]; gl.SetPoint(gl.GetN(), L, m); gl.SetPointError(gl.GetN() - 1, 0, std::sqrt(std::max(0., ql[L] / nl[L] - m * m))); }
  c.Clear(); c.Divide(1, 2);
  c.cd(1); gPad->SetMargin(0.12, 0.08, 0.14, 0.05); hr.SetLineWidth(2); hr.Draw("hist");
  { TLegend *lg = new TLegend(0.15, 0.80, 0.6, 0.92); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->AddEntry(&hr, Form("mean %.3f, rms %.3f", hr.GetMean(), hr.GetRMS()), "l"); lg->Draw(); }
  c.cd(2); gPad->SetMargin(0.12, 0.08, 0.14, 0.05); gPad->SetGridy();
  TH1D fr("fr", ";Layer;Mean ratio 2026 / 2025 (rms over pads)", 32, -0.5, 31.5); fr.SetMinimum(0.6); fr.SetMaximum(1.0); fr.Draw("axis");
  gl.SetMarkerStyle(20); gl.Draw("P same"); c.Print(pdf); fo.cd(); hr.Write(); gl.Write();
  // page 5: fitted pads
  c.Clear(); c.Divide(2, 1);
  TH2Poly *s5 = gmc::Map("map_fitted_2025", "", st25), *s6 = gmc::Map("map_fitted_2026", "", st26);
  int n25 = 0, n26 = 0; for (auto &x : st25) n25 += x.second > 1; for (auto &x : st26) n26 += x.second > 1;
  for (int k = 0; k < 2; ++k) { c.cd(k + 1); gPad->SetMargin(0.14, 0.05, 0.12, 0.08); TH2Poly *h = k ? s6 : s5; h->SetMinimum(0.5); h->SetMaximum(2.5); h->Draw("col");
    TLegend *lg = new TLegend(0.15, 0.86, 0.95, 0.95); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
    lg->SetHeader(k ? Form("2026 Nov: own MPV %d (yellow), layer mean %d (blue)", n26, (int)st26.size() - n26) : Form("2025: own MPV %d (yellow), layer mean %d (blue)", n25, (int)st25.size() - n25)); lg->Draw(); }
  c.Print(pdf); fo.cd(); s5->Write(); s6->Write();
  // page 6: every init relative to the reference init of its year
  TGraphErrors gi; gi.SetName("g_init_ratio"); std::vector<std::string> lab;
  auto add = [&](const std::vector<std::pair<std::string, std::string>> &v, std::map<int, double> &ref) {
    for (auto &x : v) { auto g = gmc::Gain(x.second); double s = 0, q = 0; int n = 0;
      for (auto &y : g) if (ref.count(y.first) && ref[y.first] > 0) { const double r = y.second / ref[y.first]; s += r; q += r * r; ++n; }
      const double m = n ? s / n : 0; gi.SetPoint(gi.GetN(), gi.GetN(), m); gi.SetPointError(gi.GetN() - 1, 0, n ? std::sqrt(std::max(0., q / n - m * m)) : 0); lab.push_back(x.first); } };
  add(i25, g25); add(i26, g26);
  c.Clear(); c.SetMargin(0.12, 0.05, 0.12, 0.05); c.SetGridy();
  TH1D fi("fi", ";Initialization;Gain / reference init of the year (rms over pads)", lab.size(), -0.5, lab.size() - 0.5);
  for (size_t k = 0; k < lab.size(); ++k) fi.GetXaxis()->SetBinLabel(k + 1, lab[k].c_str());
  fi.SetMinimum(0.9); fi.SetMaximum(1.1); fi.GetYaxis()->SetTitleOffset(1.3); fi.Draw("axis"); gi.SetMarkerStyle(20); gi.Draw("P same");
  { TLegend *lg = new TLegend(0.15, 0.85, 0.9, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetHeader("2025 inits / I5, 2026 Nov inits / N3 (4405-4537)"); lg->Draw(); }
  c.Print(pdf); fo.cd(); gi.Write();
  // page 7: mean p1 per layer
  auto g26s1 = gmc::Gain("calib/TPCParam_e72_calib_4405_4427_s1");
  TGraph gm[3]; const char *nm[3] = {"2025 final (I5)", "2026 Nov s1 (4405-4537)", "2026 Nov final (4405-4537)"}; std::map<int, double> *src[3] = {&g25, &g26s1, &g26};
  const int col[3] = {kBlack, kBlue + 1, kRed + 1};
  c.Clear(); c.SetMargin(0.12, 0.05, 0.12, 0.05); c.SetGridy();
  TH1D fl("fl", ";Layer;Mean gain p1 over the pads of the layer", 32, -0.5, 31.5); fl.SetMinimum(0.6); fl.SetMaximum(1.8); fl.Draw("axis");
  TLegend lgl(0.55, 0.75, 0.93, 0.93); lgl.SetBorderSize(0); lgl.SetFillStyle(0);
  for (int k = 0; k < 3; ++k) { std::vector<double> s(32, 0), n(32, 0); for (auto &x : *src[k]) { const int L = tpc::getLayerID(x.first); s[L] += x.second; n[L]++; }
    for (int L = 0; L < 32; ++L) if (n[L] > 0) gm[k].SetPoint(gm[k].GetN(), L, s[L] / n[L]);
    gm[k].SetName(Form("g_layer_mean_%d", k)); gm[k].SetMarkerStyle(20 + k); gm[k].SetMarkerColor(col[k]); gm[k].SetLineColor(col[k]); gm[k].Draw("PL same"); lgl.AddEntry(&gm[k], nm[k], "pl"); fo.cd(); gm[k].Write(); }
  lgl.Draw(); c.Print(pdf);
  // pages 8, 9: vs pad id
  auto mpv = [](const char *f) { std::map<int, double> m; std::ifstream in(f); std::string l;
    while (std::getline(in, l)) { if (l.empty() || l[0] == '#') continue; std::istringstream s(l); int id, L, R; double n, v, e;
      if (s >> id >> L >> R >> n >> v >> e && n >= 200 && e < 8) m[id] = v; } return m; };
  auto m25 = mpv("/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/mpv-2025/gain-group-I5-4runs_s5.txt");
  auto m26 = mpv("/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/mpv-2026/gain-group-np-all20_s2.txt");
  auto vsid = [&](const char *name, std::map<int, double> &v, double lo, double hi, const char *yt, const char *head, int color) {
    TGraph *g = new TGraph(); g->SetName(name); for (auto &x : v) g->SetPoint(g->GetN(), x.first, x.second);
    TH1D *fr2 = new TH1D(Form("fr_%s", name), Form(";Pad id;%s", yt), 10, 0, 5768); fr2->SetMinimum(lo); fr2->SetMaximum(hi); fr2->GetYaxis()->SetTitleOffset(1.3); fr2->Draw("axis");
    TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 1);
    for (int L = 1; L < 32; ++L) { const int id = tpc::GetPadId(L, 0); ln.DrawLine(id, lo, id, hi); }
    g->SetMarkerStyle(20); g->SetMarkerSize(0.35); g->SetMarkerColor(color); g->Draw("P same");
    TLegend *lg = new TLegend(0.14, 0.86, 0.85, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetHeader(Form("%s: %d pads", head, g->GetN())); lg->Draw();
    fo.cd(); g->Write(); };
  c.Clear(); c.Divide(1, 2);
  c.cd(1); gPad->SetMargin(0.10, 0.04, 0.14, 0.04); gPad->SetGridy(); vsid("g_mpv_2025", m25, 100, 300, "Landau MPV", "2025 final gain (s5), I5 4 runs", kBlack);
  c.cd(2); gPad->SetMargin(0.10, 0.04, 0.14, 0.04); gPad->SetGridy(); vsid("g_mpv_2026", m26, 100, 300, "Landau MPV", "2026 Nov final, MIP pions 0.35-0.58 GeV/c, 20 runs", kRed + 1);
  c.Print(pdf);
  c.Clear(); c.Divide(1, 2);
  c.cd(1); gPad->SetMargin(0.10, 0.04, 0.14, 0.04); gPad->SetGridy(); vsid("g_p1_2025", g25, 0.4, 2.2, "Gain p1", "2025 final gain p1 (I5)", kBlack);
  c.cd(2); gPad->SetMargin(0.10, 0.04, 0.14, 0.04); gPad->SetGridy(); vsid("g_p1_2026", g26, 0.4, 2.2, "Gain p1", "2026 Nov final gain p1 (N3 4405-4537)", kRed + 1);
  c.Print(pdf); c.Print(pdf + "]"); fo.Close();
  printf("ratio 2026/2025: mean %.3f rms %.3f; fitted pads 2025 %d, 2026 %d of %zu\n", hr.GetMean(), hr.GetRMS(), n25, n26, st25.size());
  for (int k = 0; k < gi.GetN(); ++k) printf("%s %.4f (rms %.4f)\n", lab[k].c_str(), gi.GetY()[k], gi.GetEY()[k]);
}
