// TPC Y offset per layer and per CoBo against the K18 beam track propagated by Runge-Kutta through the HS field:
// hits of the K18-tagged TPC track (is_k18 = 1, DstTPCK18HelixTracking) minus the K18 RK track y (k18 yvpHS, virtual planes every
// ~10 mm in z, linear interpolation at the hit z), events with exactly one K18 track. Runs of one initialization are added.
// Peak per layer: gaussian in +-1.5 mm around the maximum, twice (layers 0-3 have almost no beam hits).
// Output result/<label>.{txt,root,pdf}: "layer l dy err sigma entries" and "cobo c dy err sigma entries" (4 layers per CoBo).
// Usage: root -l -b -q -e ".L rk-layer.cc+" -e 'rk_layer("2451,2454", "I5", "production-r0")'
#include <cmath>
#include <fstream>
#include <map>
#include <vector>
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TTree.h"
namespace rkl {
const char *J = "/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root";
void Fill(int run, const char *dir, TH1D **hl, TH1D **hc, Long64_t nev, long &nhit)
{
  TFile fk(Form("%s/blc/run%05d_K18Tracking.root", J, run)); TTree *k = fk.IsZombie() ? 0 : (TTree *)fk.Get("k18");
  TFile fp(Form("%s/%s/run%05d_DstTPCK18HelixTracking.root", J, dir, run)); TTree *t = fp.IsZombie() ? 0 : (TTree *)fp.Get("tpc");
  if (!k || !t) { printf("run %d: missing input\n", run); return; }
  UInt_t ek; Int_t nk; std::vector<std::vector<double>> *zv = 0, *yv = 0;
  k->SetBranchStatus("*", 0); for (auto b : {"event_number", "ntK18", "zvpHS", "yvpHS"}) k->SetBranchStatus(b, 1);
  k->SetBranchAddress("event_number", &ek); k->SetBranchAddress("ntK18", &nk); k->SetBranchAddress("zvpHS", &zv); k->SetBranchAddress("yvpHS", &yv);
  std::map<UInt_t, std::pair<std::vector<double>, std::vector<double>>> m;
  const Long64_t nk_ = nev > 0 ? std::min(nev, k->GetEntries()) : k->GetEntries();
  for (Long64_t i = 0; i < nk_; i++) { k->GetEntry(i); if (nk == 1 && zv->size() == 1 && (*zv)[0].size() > 3) m[ek] = {(*zv)[0], (*yv)[0]}; }
  UInt_t ev; Int_t nt; std::vector<int> *isk = 0; std::vector<std::vector<double>> *hy = 0, *hz = 0, *hla = 0;
  t->SetBranchStatus("*", 0); for (auto b : {"event_number", "ntTpc", "is_k18", "hitpos_y", "hitpos_z", "hitlayer"}) t->SetBranchStatus(b, 1);
  t->SetBranchAddress("event_number", &ev); t->SetBranchAddress("ntTpc", &nt); t->SetBranchAddress("is_k18", &isk);
  t->SetBranchAddress("hitpos_y", &hy); t->SetBranchAddress("hitpos_z", &hz); t->SetBranchAddress("hitlayer", &hla);
  const Long64_t nt_ = nev > 0 ? std::min(nev, t->GetEntries()) : t->GetEntries();
  for (Long64_t i = 0; i < nt_; i++) {
    t->GetEntry(i); auto it = m.find(ev); if (it == m.end()) continue;
    const auto &Z = it->second.first; const auto &Y = it->second.second;
    for (int q = 0; q < nt; q++) {
      if ((*isk)[q] != 1) continue;
      for (size_t j = 0; j < (*hy)[q].size(); j++) {
        const double z = (*hz)[q][j]; const int L = (int)(*hla)[q][j]; if (L < 0 || L > 31) continue;
        size_t a = 0; while (a + 1 < Z.size() && Z[a + 1] < z) a++;
        if (a + 1 >= Z.size() || Z[a] > z) continue;
        const double d = (*hy)[q][j] - (Y[a] + (Y[a + 1] - Y[a]) * (z - Z[a]) / (Z[a + 1] - Z[a]));
        hl[L]->Fill(d); hc[L / 4]->Fill(d); ++nhit;
      }
    }
  }
  printf("run %d: K18 events %zu\n", run, m.size());
}
bool Peak(TH1D *h, double &m, double &e, double &s)
{
  if (h->GetEntries() < 200) return false;
  m = h->GetBinCenter(h->GetMaximumBin()); TF1 g("g", "gaus", m - 1.5, m + 1.5); h->Fit(&g, "QRN");
  g.SetRange(g.GetParameter(1) - 1.5, g.GetParameter(1) + 1.5); h->Fit(&g, "QRN");
  m = g.GetParameter(1); e = g.GetParError(1); s = std::fabs(g.GetParameter(2)); return true;
}
}
void rk_layer(const char *runs, const char *label, const char *dir = "production-r0", Long64_t nev = -1)
{
  gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
  TH1D *hl[32], *hc[8];
  for (int l = 0; l < 32; l++) hl[l] = new TH1D(Form("h_layer%02d", l), ";TPC hit y - K18 RK y [mm];Hits", 400, -20, 20);
  for (int c = 0; c < 8; c++) hc[c] = new TH1D(Form("h_cobo%d", c), ";TPC hit y - K18 RK y [mm];Hits", 400, -20, 20);
  long nhit = 0; int nrun = 0;
  TObjArray *a = TString(runs).Tokenize(",");
  for (int i = 0; i < a->GetEntries(); i++) { rkl::Fill(((TObjString *)a->At(i))->String().Atoi(), dir, hl, hc, nev, nhit); ++nrun; }
  std::ofstream txt(Form("result/%s.txt", label));
  txt << "# " << label << ": runs " << runs << " (" << dir << "), " << nhit << " hits; TPC hit y - K18 RK y\n# kind id dy[mm] err sigma entries\n";
  TGraphErrors gl, gc; gl.SetName("g_layer_dy"); gc.SetName("g_cobo_dy");
  for (int l = 0; l < 32; l++) { double m, e, s; if (!rkl::Peak(hl[l], m, e, s)) continue;
    txt << "layer " << l << " " << m << " " << e << " " << s << " " << hl[l]->GetEntries() << "\n"; gl.SetPoint(gl.GetN(), l, m); gl.SetPointError(gl.GetN() - 1, 0, e); }
  for (int c = 0; c < 8; c++) { double m, e, s; if (!rkl::Peak(hc[c], m, e, s)) continue;
    txt << "cobo " << c << " " << m << " " << e << " " << s << " " << hc[c]->GetEntries() << "\n"; gc.SetPoint(gc.GetN(), c, m); gc.SetPointError(gc.GetN() - 1, 0, e); }
  txt.close();
  TCanvas cv("cv", "", 800, 680); cv.SetCanvasSize(800, 680); cv.SetMargin(0.13, 0.08, 0.12, 0.05); cv.SetGridy();
  TH1D fr("fr", ";Layer;TPC hit y - K18 RK y (peak) [mm]", 32, -0.5, 31.5); fr.SetMinimum(-1.5); fr.SetMaximum(1.5); fr.Draw("axis");
  gl.SetMarkerStyle(20); gl.Draw("P same");
  TLegend lg(0.15, 0.85, 0.7, 0.93); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetHeader(Form("%s: %d runs", label, nrun)); lg.Draw();
  cv.Print(Form("result/%s.pdf", label));
  TFile fo(Form("result/%s.root", label), "RECREATE"); gl.Write(); gc.Write(); for (auto *h : hl) h->Write(); for (auto *h : hc) h->Write(); fo.Close();
  printf("rk_layer %s: %d runs, %ld hits\n", label, nrun, nhit);
}
