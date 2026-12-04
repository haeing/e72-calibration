// Pad maps (TPC pad display) of the exclusive residual Y per pad (pad-y-offset.cc output, cluster size 1, pads with >= 100 hits),
// two pages per initialization: pad map and dy vs pad id (dashed lines: layer boundaries); dy = remaining Y offset of the pad with the
// parameter of the DST.
// Input: list "label|file" (pad-y-offset txt: runs layer row nent status dy dy_err sigma). Output <out>.{pdf,root}.
// Usage: root -l -b -q -e ".L exy-map-draw.cc+" -e 'exy_map_draw("I5 2447 2451|/path/pad-y-offset-run02447_02451_1_size1.txt;...", "out")'
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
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
void exy_map_draw(const char *list, const char *out, double range = 1.0)
{
  gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetNumberContours(255);
  TFile fo(Form("%s.root", out), "RECREATE");
  TCanvas c("c", "", 800, 680); c.SetCanvasSize(800, 680); const TString pdf = Form("%s.pdf", out); c.Print(pdf + "[");
  TObjArray *items = TString(list).Tokenize(";");
  for (int i = 0; i < items->GetEntries(); ++i) {
    TString it = ((TObjString *)items->At(i))->String(); const TString label = it(0, it.First('|')), file = it(it.First('|') + 1, it.Length());
    TH2Poly *h = tpcdisp::MakeTPCPadMap(Form("map_dy_%d", i), "");
    TH1D hd(Form("h_dy_%d", i), "", 100, -2, 2); double s2in = 0, s2out = 0; int nin = 0, nout = 0;
    TGraph *gid = new TGraph(); gid->SetName(Form("g_dy_vs_pad_%d", i));
    std::ifstream in(file.Data()); std::string l;
    while (std::getline(in, l)) { if (l.empty() || l[0] == '#') continue; std::istringstream s(l); std::string r; int L, R, st; double n, dy;
      if (!(s >> r >> L >> R >> n >> st >> dy) || !(st == 0 || st == 1) || n < 100) continue;
      h->SetBinContent(tpc::GetPadId(L, R) + 1, dy); hd.Fill(dy); gid->SetPoint(gid->GetN(), tpc::GetPadId(L, R), dy); (L < 10 ? s2in : s2out) += dy * dy; (L < 10 ? nin : nout)++; }
    c.Clear(); c.SetMargin(0.13, 0.15, 0.12, 0.05); h->GetXaxis()->SetTitle("Z [mm]"); h->GetYaxis()->SetTitle("X [mm]"); h->GetYaxis()->SetTitleOffset(1.3);
    h->SetMinimum(-range); h->SetMaximum(range); h->Draw("colz");
    TLegend *lg = new TLegend(0.15, 0.85, 0.85, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
    lg->SetHeader(Form("%s: exclusive residual Y [mm], %d pads", label.Data(), nin + nout));
    lg->AddEntry((TObject *)0, Form("rms inner (L0-9) %.2f, outer (L10-31) %.2f mm", nin ? std::sqrt(s2in / nin) : 0., nout ? std::sqrt(s2out / nout) : 0.), ""); lg->Draw();
    c.Print(pdf);
    c.Clear(); c.SetMargin(0.13, 0.04, 0.12, 0.05); c.SetGridy();
    TH1D *fr = new TH1D(Form("fr_%d", i), ";Pad id;Exclusive residual Y [mm]", 10, 0, 5768); fr->SetMinimum(-2 * range); fr->SetMaximum(2 * range); fr->GetYaxis()->SetTitleOffset(1.2); fr->Draw("axis");
    TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 1); for (int L = 1; L < 32; ++L) { const int id = tpc::GetPadId(L, 0); ln.DrawLine(id, -2 * range, id, 2 * range); }
    gid->SetMarkerStyle(20); gid->SetMarkerSize(0.35); gid->Draw("P same");
    TLegend *lg2 = new TLegend(0.12, 0.86, 0.85, 0.94); lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextSize(0.033); lg2->SetHeader(Form("%s: %d pads", label.Data(), gid->GetN())); lg2->Draw();
    c.Print(pdf); c.SetGridy(0); fo.cd(); h->Write(); hd.Write(); gid->Write();
  }
  c.Print(pdf + "]"); fo.Close();
}
