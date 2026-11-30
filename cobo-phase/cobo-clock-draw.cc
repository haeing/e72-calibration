// Redraw every <dirbase>/<Init>_run<a>-<b>/cobo-clock-run<run>.root (output of cobo-clock.cc) into a PDF of one layout:
//   page 1: run, initialization, parameter used for page 3, fitted p1 and the p1 of the final TPCPRM per CoBo (table)
//   page 2: raw clock (TPCHit_ResY_vs_ClockTime_CoBo<c>_RawClock) with the peak trace and the step fit fshift<c>
//   page 3: clock corrected in the DST (TPCHit_ResY_vs_ClockTime_CoBo<c>) with the peak trace
// The parameter used for page 3 is taken from <dirbase>/runs.txt (directory, run, parameter).
// Usage: root -l -b -q -e ".L cobo-clock-draw.cc+" -e "cobo_clock_draw()"   (or cobo_clock_draw("I5_run2447-2468") for one directory; dirbase default "result")
#include "cobo-clock.cc"
#include <map>
#include <TLegend.h>
#include <TPaveText.h>
#include <TObjString.h>
#include <TObjArray.h>

namespace fd {
const char *kParam = "/group/had/sks/Users/haein/work/e72/ana/e72/param";
// final TPCPRM CoBo p1 of a directory <Init>_run<a>-<b> (r0 conf; N1 s1 conf)
std::vector<double> FinalP1(const TString &dir)
{
  std::vector<double> p1;
  TString rg = dir(dir.Index("_run") + 4, dir.Length()); rg.ReplaceAll("-", "_");
  TString conf = dir.BeginsWith("N1_") ? Form("%s/conf/analyzer_e72_calib_4323_4351_s1.conf", kParam)
                                       : Form("%s/conf/analyzer_e72_calib_%s_r0.conf", kParam, rg.Data());
  std::ifstream fc(conf.Data()); std::string l, prm;
  while (std::getline(fc, l)) { std::istringstream s(l); std::string k, v; s >> k >> v; if (k == "TPCPRM:") prm = v; }
  if (prm.empty()) return p1;
  TString path = prm.c_str(); path.ReplaceAll("../", TString(kParam) + "/");
  std::ifstream fp(path.Data());
  while (std::getline(fp, l)) {
    if (l.empty() || l[0] == '#') continue;
    std::istringstream s(l); double a, b, t, p0, q; if (s >> a >> b >> t >> p0 >> q && t == 3) p1.push_back(q);
  }
  return p1;
}
std::map<TString, TString> MadeWith(const char *table)
{
  std::map<TString, TString> m; std::ifstream f(table); std::string l;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] == '#') continue;
    TObjArray *a = TString(l.c_str()).Tokenize("\t");
    if (a->GetEntries() >= 3) m[((TObjString *)a->At(0))->String() + "/" + ((TObjString *)a->At(1))->String()] = ((TObjString *)a->At(2))->String();
    delete a;
  }
  return m;
}
} // namespace fd

void cobo_clock_draw(const char *only = "", const char *dirbase = "result")
{
  gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPaperSize(28, 14);
  const TString base = dirbase;
  auto made = fd::MadeWith(base + "/runs.txt");
  TString list = gSystem->GetFromPipe(Form("cd %s && ls -d I*_run* N*_run* other 2>/dev/null", base.Data()));
  TObjArray *dirs = list.Tokenize("\n");
  int nout = 0;
  for (int id = 0; id < dirs->GetEntries(); ++id) {
    const TString dir = ((TObjString *)dirs->At(id))->String();
    if (strlen(only) && dir != only) continue;
    const std::vector<double> fin = fd::FinalP1(dir);
    TString files = gSystem->GetFromPipe(Form("ls %s/%s/cobo-clock-run*.root 2>/dev/null", base.Data(), dir.Data()));
    TObjArray *fl = files.Tokenize("\n");
    for (int ifl = 0; ifl < fl->GetEntries(); ++ifl) {
      const TString fn = ((TObjString *)fl->At(ifl))->String();
      TFile f(fn); if (f.IsZombie()) continue;
      TString rs = fn(fn.Index("run0") + 4, 5); rs.ReplaceAll(".", ""); const int run = rs.Atoi();
      TString key = dir + "/" + Form("%d", run); TString mw = made.count(key) ? made[key] : TString("unknown");
      TString pdf = fn; pdf.ReplaceAll(".root", ".pdf");
      TCanvas c("c", "", 1600, 800);
      // page 1
      TPaveText pt(0.05, 0.05, 0.95, 0.95, "NDC"); pt.SetFillColor(0); pt.SetBorderSize(1); pt.SetTextAlign(12); pt.SetTextFont(42); pt.SetTextSize(0.035);
      pt.AddText(Form("CoBo clock-time correction, run %d  (%s)", run, dir.Data()));
      pt.AddText(Form("Page 2: raw clock + step fit.  Page 3: clock corrected in the DST with: %s", mw.Data()));
      TString a = "Fitted p1 [ns] CoBo 0-7:", b = "Final TPCPRM p1 [ns]:";
      for (int k = 0; k < 8; ++k) { TF1 *fs = (TF1 *)f.Get(Form("fshift%d", k)); a += fs ? Form("  %.2f", fs->GetParameter(1)) : "  -"; if (k < (int)fin.size()) b += Form("  %.2f", fin[k]); }
      if (fin.empty()) b += "  (none)";
      pt.AddText(a); pt.AddText(b); pt.AddText("Source: cobo-clock.cc output, redrawn by cobo-clock-draw.cc");
      pt.Draw(); c.Print(pdf + "(");
      // pages 2, 3
      for (int page = 2; page <= 3; ++page) {
        c.Clear(); c.Divide(4, 2);
        std::vector<TObject *> keep;
        for (int k = 0; k < 8; ++k) {
          c.cd(k + 1); gPad->SetMargin(0.14, 0.13, 0.12, 0.05);
          TH2D *h = (TH2D *)f.Get(Form(page == 2 ? "TPCHit_ResY_vs_ClockTime_CoBo%d_RawClock" : "TPCHit_ResY_vs_ClockTime_CoBo%d", k));
          if (!h) continue;
          TH1D *t = PeakTrace(h, Form("t%d_%d", page, k)); keep.push_back(t);
          double ym = 0, n = 0; for (int i = 1; i <= t->GetNbinsX(); ++i) if (t->GetBinError(i) > 0) { ym += t->GetBinContent(i); ++n; }
          ym = n ? ym / n : 0;
          h->GetXaxis()->SetRangeUser(-60., 60.); h->GetYaxis()->SetRangeUser(ym - 10., ym + 14.);
          h->GetXaxis()->SetTitle("Clock time [ns]"); h->GetYaxis()->SetTitle("Residual Y (TPC hit - BcOut) [mm]");
          h->GetYaxis()->SetTitleOffset(1.4); h->Draw("colz");
          t->SetMarkerStyle(20); t->SetMarkerSize(0.4); t->SetMarkerColor(kBlack); t->SetLineColor(kBlack); t->Draw("e same");
          TLegend *lg = new TLegend(0.16, 0.82, 0.86, 0.94); keep.push_back(lg); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
          lg->SetHeader(Form("CoBo %d, %s", k, page == 2 ? "raw clock" : "after correction"));
          TF1 *fs = page == 2 ? (TF1 *)f.Get(Form("fshift%d", k)) : nullptr;
          if (fs) { fs->SetLineColor(kRed); fs->SetLineWidth(2); fs->SetNpx(2000); fs->Draw("same"); lg->AddEntry(fs, Form("step fit p1 = %.2f ns", fs->GetParameter(1)), "l"); }
          else lg->AddEntry(t, "peak trace", "p");
          lg->Draw();
        }
        c.Print(pdf + (page == 3 ? ")" : ""));
        for (auto *o : keep) delete o;
      }
      ++nout;
    }
    delete fl;
  }
  delete dirs;
  printf("cobo_clock_draw: %d PDFs\n", nout);
}
