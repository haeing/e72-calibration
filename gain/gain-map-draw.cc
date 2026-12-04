// Pad-by-pad MIP cluster dE MPV (gain-group.cc output) with the final gain, two pages per set of runs:
// pad map and MPV vs pad id (dashed lines: layer boundaries). Pads with >= 100 entries and MPV error < 10.
// Input: list "label|file" (txt: padid layer row entries mpv mpv_err). Output <out>.{pdf,root}.
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include "TCanvas.h"
#include "TEllipse.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2Poly.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TPolyLine.h"
#include "TROOT.h"
#include "TStyle.h"
#include "../TPCPadHelper.hh"
#include "../TPCEventDisplayHelper.hh"
void gain_map_draw(const char *list, const char *out, double lo = 160, double hi = 240)
{
  gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetNumberContours(255);
  TFile fo(Form("%s.root", out), "RECREATE");
  TCanvas c("c", "", 800, 680); c.SetCanvasSize(800, 680); const TString pdf = Form("%s.pdf", out); c.Print(pdf + "[");
  TObjArray *items = TString(list).Tokenize(";");
  for (int i = 0; i < items->GetEntries(); ++i) {
    TString it = ((TObjString *)items->At(i))->String(); const TString label = it(0, it.First('|')), file = it(it.First('|') + 1, it.Length());
    TH2Poly *h = tpcdisp::MakeTPCPadMap(Form("map_mpv_%d", i), "");
    TGraph *g = new TGraph(); g->SetName(Form("g_mpv_vs_pad_%d", i)); double s = 0, s2 = 0;
    std::ifstream in(file.Data()); std::string l;
    while (std::getline(in, l)) { if (l.empty() || l[0] == '#') continue; std::istringstream ss(l); int id, L, R; double n, m, e;
      if (!(ss >> id >> L >> R >> n >> m >> e) || n < 100 || e >= 10) continue;
      h->SetBinContent(id + 1, m); g->SetPoint(g->GetN(), id, m); s += m; s2 += m * m; }
    const int n = g->GetN(); const double mean = n ? s / n : 0, rms = n ? std::sqrt(s2 / n - mean * mean) : 0;
    c.Clear(); c.SetMargin(0.13, 0.15, 0.12, 0.05); c.SetGridy(0); h->GetXaxis()->SetTitle("Z [mm]"); h->GetYaxis()->SetTitle("X [mm]"); h->GetYaxis()->SetTitleOffset(1.3);
    h->SetMinimum(lo); h->SetMaximum(hi); h->Draw("colz");
    TLegend *lg = new TLegend(0.15, 0.85, 0.85, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
    lg->SetHeader(Form("%s: MIP dE MPV, %d pads", label.Data(), n)); lg->AddEntry((TObject *)0, Form("mean %.1f, rms %.1f", mean, rms), ""); lg->Draw();
    c.Print(pdf);
    c.Clear(); c.SetMargin(0.13, 0.04, 0.12, 0.05); c.SetGridy();
    TH1D *fr = new TH1D(Form("fr_%d", i), ";Pad id;MIP dE MPV", 10, 0, 5768); fr->SetMinimum(lo - 40); fr->SetMaximum(hi + 40); fr->GetYaxis()->SetTitleOffset(1.2); fr->Draw("axis");
    TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 1); for (int L = 1; L < 32; ++L) { const int id = tpc::GetPadId(L, 0); ln.DrawLine(id, lo - 40, id, hi + 40); }
    g->SetMarkerStyle(20); g->SetMarkerSize(0.35); g->Draw("P same");
    TLegend *lg2 = new TLegend(0.15, 0.86, 0.85, 0.94); lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextSize(0.033); lg2->SetHeader(Form("%s: %d pads, mean %.1f", label.Data(), n, mean)); lg2->Draw();
    c.Print(pdf); fo.cd(); h->Write(); g->Write();
  }
  c.Print(pdf + "]"); fo.Close();
}
