// Draw a short PDF for every <dirbase>/<Init>_run<a>-<b>/gain-run<run>_<gain>.root (output of physics-padgain-k18.cc):
//   page 1: run, initialization, gain of the DST, use (from runs.txt), fitted pads, mean and rms of the MPV
//   page 2: MIP pion selection (dE/dx vs p/z), MPV per pad (pad map), MPV distribution, MPV vs pad id
// Usage: root -l -b -q -e ".L padgain-draw.cc+" -e "padgain_draw()"   (or padgain_draw("I5_run2447-2468") for one directory)
#include <fstream>
#include <map>
#include <string>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH2Poly.h>
#include <TLegend.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TPaveText.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

void padgain_draw(const char *only = "", const char *dirbase = "result", const char *table = "result/runs.txt")
{
  gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPaperSize(20, 20);
  const TString base = dirbase;
  std::map<TString, TString> use;
  { std::ifstream f(table); std::string l;
    while (std::getline(f, l)) { if (l.empty() || l[0] == '#') continue; TObjArray *a = TString(l.c_str()).Tokenize("\t");
      if (a->GetEntries() >= 4) use[((TObjString *)a->At(0))->String() + "/" + ((TObjString *)a->At(1))->String() + "_" + ((TObjString *)a->At(2))->String()] = ((TObjString *)a->At(3))->String();
      delete a; } }
  TObjArray *files = gSystem->GetFromPipe(Form("ls %s/*/gain-run*.root 2>/dev/null", base.Data())).Tokenize("\n");
  int nout = 0;
  for (int i = 0; i < files->GetEntries(); ++i) {
    const TString fn = ((TObjString *)files->At(i))->String();
    TString dir = gSystem->BaseName(gSystem->GetDirName(fn).Data()); if (strlen(only) && dir != only) continue;
    TString tag = gSystem->BaseName(fn.Data()); tag.ReplaceAll("gain-run0", ""); tag.ReplaceAll(".root", "");   // <run>_<gain>
    const TString run = tag(0, tag.First('_')), gain = tag(tag.First('_') + 1, tag.Length());
    TFile f(fn); if (f.IsZombie()) continue;
    TH2D *hmip = (TH2D *)f.Get("h_mip_pion_cut"); TH2Poly *hmap = (TH2Poly *)f.Get("TPC_gain"); TGraph *g = (TGraph *)f.Get("graph_gain");
    if (!g || !hmap) continue;
    TH1D hd("hd", ";Landau MPV of the MIP cluster dE;Pads", 60, 100, 300);
    for (int k = 0; k < g->GetN(); ++k) hd.Fill(g->GetY()[k]);
    TString pdf = fn; pdf.ReplaceAll(".root", ".pdf");
    TCanvas c("c", "", 1000, 1000);
    TPaveText pt(0.05, 0.25, 0.95, 0.75, "NDC"); pt.SetFillColor(0); pt.SetBorderSize(1); pt.SetTextAlign(12); pt.SetTextFont(42); pt.SetTextSize(0.03);
    pt.AddText(Form("TPC pad gain, run %s  (%s)", run.Data(), dir.Data()));
    pt.AddText(Form("Gain (TPCPRM type0) of the DST: %s", gain.Data()));
    TString key = dir + "/" + run + "_" + gain; pt.AddText(Form("Used in: %s", use.count(key) ? use[key].Data() : "-"));
    pt.AddText(Form("Pads with an MPV fit (> 100 entries): %d", g->GetN()));
    pt.AddText(Form("MPV mean %.1f, rms %.1f (target 200)", hd.GetMean(), hd.GetRMS()));
    pt.AddText("Source: physics-padgain-k18.cc output, drawn by padgain-draw.cc");
    pt.Draw(); c.Print(pdf + "(");
    c.Clear(); c.Divide(2, 2);
    c.cd(1); gPad->SetMargin(0.15, 0.15, 0.13, 0.05); gPad->SetLogz();
    if (hmip) { hmip->GetXaxis()->SetTitle("p/z [GeV/c]"); hmip->GetYaxis()->SetTitle("TPC <dE/dx> [a.u.]"); hmip->GetYaxis()->SetTitleOffset(1.5);
      const double y1 = hmip->GetYaxis()->GetBinUpEdge(hmip->FindLastBinAbove(0, 2)), x0 = hmip->GetXaxis()->GetBinLowEdge(hmip->FindFirstBinAbove(0, 1)), x1 = hmip->GetXaxis()->GetBinUpEdge(hmip->FindLastBinAbove(0, 1));
      hmip->GetYaxis()->SetRangeUser(0, 2 * y1); hmip->GetXaxis()->SetRangeUser(x0 - 0.2 * (x1 - x0), x1 + 0.2 * (x1 - x0)); hmip->Draw("colz");
      TLegend *l = new TLegend(0.18, 0.85, 0.80, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.04); l->SetHeader("MIP pion selection"); l->Draw(); }
    c.cd(2); gPad->SetMargin(0.15, 0.15, 0.13, 0.05);
    hmap->SetMinimum(150); hmap->SetMaximum(250); hmap->GetXaxis()->SetTitle("Z [mm]"); hmap->GetYaxis()->SetTitle("X [mm]"); hmap->GetYaxis()->SetTitleOffset(1.5); hmap->Draw("colz");
    { TLegend *l = new TLegend(0.18, 0.85, 0.80, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.04); l->SetHeader("MPV per pad (150-250)"); l->Draw(); }
    c.cd(3); gPad->SetMargin(0.15, 0.08, 0.13, 0.05);
    hd.SetLineWidth(2); hd.GetYaxis()->SetTitleOffset(1.5); hd.Draw("hist");
    { TLegend *l = new TLegend(0.55, 0.82, 0.92, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.04); l->AddEntry(&hd, Form("mean %.1f, rms %.1f", hd.GetMean(), hd.GetRMS()), "l"); l->Draw(); }
    c.cd(4); gPad->SetMargin(0.15, 0.08, 0.13, 0.05); gPad->SetGridy();
    TH1D fr("fr", ";Pad id;Landau MPV", 10, 0, 5800); fr.SetMinimum(100); fr.SetMaximum(300); fr.GetYaxis()->SetTitleOffset(1.5); fr.Draw("axis");
    g->SetMarkerStyle(20); g->SetMarkerSize(0.3); g->Draw("P same");
    c.Print(pdf + ")"); ++nout;
  }
  delete files;
  printf("padgain_draw: %d PDFs\n", nout);
}
