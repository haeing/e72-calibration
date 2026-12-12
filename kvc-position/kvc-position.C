// KVC position from the pictures of the KVC target card over the tape measure (pictures/*_zoom.jpg).
// Per picture:
//   tape: the rows of the tape ticks (rows with many narrow dark minima), the ticks (2 mm) in the column
//         darkness profile, their index k from a linear fit x = a + b k, the cm ticks = the phase k mod 5
//         with the longest ticks, values from the reference cm tick of kvc-pictures.txt, fit x = A + B v
//   card: the green lines q = G - (R+B)/2 above the local background (the card is bluish white, the lines
//         are faint); near the crosshair position read by eye (kvc-pictures.txt): the row of the horizontal
//         line, then the vertical line = the highest column of q in the card rows within 0.12 cm of it;
//         check: the midpoint of the inner circle, from its crossings left and right next to the horizontal line
//   reading v = (x_cross - A) / B [cm]; position = 250 mm + 10 (v - v_ref) with v_ref the reading of the
//   first picture in the table (runs 2213-2276, KVC at 250 mm).
// Output: result/kvc_position.pdf (summary, then one page per picture with the found ticks and lines;
// picture pages as PNG -> PDF with ImageMagick, merged with pdfunite) and result/kvc_position.txt.
//   root -l -b -q -e '.L kvc-position.C+' -e 'kvc_position()'
#include <TROOT.h>
#include <TASImage.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLine.h>
#include <TMarker.h>
#include <TLegend.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TMath.h>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <cstdio>

namespace kvc {

struct Img {
  int W = 0, H = 0;
  std::vector<float> g, gr;  // gray, green excess G - (R+B)/2
  float gray(int x, int y) const { return g[y * W + x]; }
  float green(int x, int y) const { return gr[y * W + x]; }
};

struct Result {
  TString pic, runs;
  double refX = 0, refCm = 0, cx0 = 0, cy0 = 0;
  int y0 = 0, y1 = 0, hRow = 0;
  std::vector<double> tx;       // tick x [px]
  std::vector<int> tk;          // tick index
  std::vector<double> tlen;     // tick length [rows]
  int cmPhase = 0;
  double A = 0, B = 0, rms = 0; // x = A + B v
  double xCross = 0, xCircle = 0, xL = 0, xR = 0;
  double reading = 0, pos = 0, posCircle = 0;
  bool ok = false;
};

Img Load(const TString& f)
{
  Img im;
  TASImage a(f);
  im.W = a.GetWidth(); im.H = a.GetHeight();
  UInt_t* p = a.GetArgbArray();
  im.g.resize(im.W * im.H); im.gr.resize(im.W * im.H);
  for (int i = 0; i < im.W * im.H; ++i) {
    const float r = (p[i] >> 16) & 0xff, gg = (p[i] >> 8) & 0xff, b = p[i] & 0xff;
    im.g[i] = 0.299 * r + 0.587 * gg + 0.114 * b;
    im.gr[i] = gg - 0.5 * (r + b);
  }
  return im;
}

double Median(std::vector<double> v)
{
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

// number of narrow dark minima in row y (tick candidates)
int Minima(const Img& im, int y)
{
  const int w = 5; int n = 0;
  for (int x = w; x < im.W - w; ++x) {
    const float c = im.gray(x, y);
    bool lmin = true;
    for (int d = -2; d <= 2 && lmin; ++d)
      if (d != 0 && im.gray(x + d, y) < c) lmin = false;
    if (!lmin || im.gray(x - 1, y) == c) continue;
    float mx = 0;
    for (int d = -w; d <= w; ++d) mx = std::max(mx, im.gray(x + d, y));
    if (mx > 120 && mx - c > 40) ++n;
  }
  return n;
}

void Tape(const Img& im, Result& R)
{
  // tick rows: the longest block of rows (lower 70 % of the picture) with >= 50 % of the most minima
  std::vector<int> s(im.H, 0); int smax = 0;
  for (int y = im.H * 0.3; y < im.H; ++y) { s[y] = Minima(im, y); smax = std::max(smax, s[y]); }
  int best0 = 0, best1 = -1, cur0 = -1, gap = 0;
  for (int y = im.H * 0.3; y < im.H; ++y) {
    if (s[y] >= 0.5 * smax) {
      if (cur0 < 0) cur0 = y;
      gap = 0;
      if (y - cur0 > best1 - best0) { best0 = cur0; best1 = y; }
    } else if (cur0 >= 0 && ++gap > 1) { cur0 = -1; gap = 0; }
  }
  R.y0 = best0; R.y1 = best1;
  // column darkness profile in the tick rows
  const int ya = R.y0 + 0.15 * (R.y1 - R.y0), yb = R.y0 + 0.85 * (R.y1 - R.y0);
  std::vector<double> D(im.W, 0);
  for (int x = 0; x < im.W; ++x) {
    for (int y = ya; y <= yb; ++y) D[x] += 255. - im.gray(x, y);
    D[x] /= (yb - ya + 1);
  }
  const double med = Median(D), mx = *std::max_element(D.begin(), D.end());
  const double thr = med + 0.3 * (mx - med);
  std::vector<double> px;
  for (int x = 2; x < im.W - 2; ++x) {
    if (D[x] < thr) continue;
    bool lmax = true;
    for (int d = -2; d <= 2 && lmax; ++d)
      if (d != 0 && D[x + d] > D[x]) lmax = false;
    if (!lmax) continue;
    double sw = 0, sx = 0;
    for (int d = -2; d <= 2; ++d) { const double w = std::max(0., D[x + d] - med); sw += w; sx += w * (x + d); }
    const double xc = sx / sw;
    if (!px.empty() && xc - px.back() < 3) continue;
    px.push_back(xc);
  }
  // spacing and index
  std::vector<double> dd;
  for (size_t i = 1; i < px.size(); ++i) dd.push_back(px[i] - px[i - 1]);
  double p = Median(dd);
  for (int it = 0; it < 3; ++it) {  // spacing from the differences near the median
    std::vector<double> d2;
    for (double d : dd) if (d > 0.7 * p && d < 1.3 * p) d2.push_back(d);
    if (!d2.empty()) p = Median(d2);
  }
  // keep peaks on the grid: x0 = the peak with the most grid neighbours
  double a = px.empty() ? 0 : px[0], b = p;
  std::vector<int> k(px.size());
  for (int it = 0; it < 5; ++it) {
    std::vector<double> X, K;
    for (size_t i = 0; i < px.size(); ++i) {
      const double kk = (px[i] - a) / b; k[i] = TMath::Nint(kk);
      if (std::fabs(kk - k[i]) < 0.25) { X.push_back(px[i]); K.push_back(k[i]); }
    }
    if (X.size() < 5) break;
    double sk = 0, sx = 0, skk = 0, skx = 0; const int n = X.size();
    for (int i = 0; i < n; ++i) { sk += K[i]; sx += X[i]; skk += K[i] * K[i]; skx += K[i] * X[i]; }
    b = (n * skx - sk * sx) / (n * skk - sk * sk); a = (sx - b * sk) / n;
  }
  R.tx.clear(); R.tk.clear(); R.tlen.clear();
  // tick length: dark rows downward from y0 (threshold halfway between tape white and tick black)
  std::vector<double> row;
  for (int x = 0; x < im.W; ++x) row.push_back(im.gray(x, (R.y0 + R.y1) / 2));
  std::sort(row.begin(), row.end());
  const double gthr = 0.5 * (row[row.size() * 0.9] + row[row.size() * 0.1]);
  for (size_t i = 0; i < px.size(); ++i) {
    const double kk = (px[i] - a) / b;
    if (std::fabs(kk - TMath::Nint(kk)) > 0.25) continue;
    const int xc = TMath::Nint(px[i]);
    int y = R.y0, miss = 0, yend = R.y0;
    for (; y < im.H; ++y) {
      float m = 255;
      for (int d = -1; d <= 1; ++d) if (xc + d >= 0 && xc + d < im.W) m = std::min(m, im.gray(xc + d, y));
      if (m < gthr) { yend = y; miss = 0; } else if (++miss > 1) break;
    }
    R.tx.push_back(px[i]); R.tk.push_back(TMath::Nint(kk)); R.tlen.push_back(yend - R.y0);
  }
  // cm ticks: the phase with the longest ticks
  double bestL = -1;
  for (int ph = 0; ph < 5; ++ph) {
    double sl = 0; int n = 0;
    for (size_t i = 0; i < R.tk.size(); ++i)
      if (((R.tk[i] - ph) % 5 + 5) % 5 == 0) { sl += R.tlen[i]; ++n; }
    if (n && sl / n > bestL) { bestL = sl / n; R.cmPhase = ph; }
  }
  // values from the reference cm tick, fit x = A + B v
  int kref = 0; double dmin = 1e9;
  for (size_t i = 0; i < R.tk.size(); ++i)
    if (((R.tk[i] - R.cmPhase) % 5 + 5) % 5 == 0 && std::fabs(R.tx[i] - R.refX) < dmin) {
      dmin = std::fabs(R.tx[i] - R.refX); kref = R.tk[i];
    }
  double sv = 0, sx = 0, svv = 0, svx = 0; const int n = R.tk.size();
  for (int i = 0; i < n; ++i) {
    const double v = R.refCm + (R.tk[i] - kref) / 5.;
    sv += v; sx += R.tx[i]; svv += v * v; svx += v * R.tx[i];
  }
  R.B = (n * svx - sv * sx) / (n * svv - sv * sv); R.A = (sx - R.B * sv) / n;
  double s2 = 0;
  for (int i = 0; i < n; ++i) {
    const double v = R.refCm + (R.tk[i] - kref) / 5.;
    s2 += std::pow(R.tx[i] - R.A - R.B * v, 2);
  }
  R.rms = n > 2 ? std::sqrt(s2 / (n - 2)) : 0;
  R.ok = n >= 8;
}

void Card(const Img& im, Result& R)
{
  const double sc = R.B;  // px per cm
  auto clampx = [&](double x) { return std::max(0, std::min(im.W - 1, int(x))); };
  auto clampy = [&](double y) { return std::max(0, std::min(im.H - 1, int(y))); };
  const int xa = clampx(R.cx0 - 0.6 * sc), xb = clampx(R.cx0 + 0.6 * sc);
  // horizontal line: the row with the highest q above the rows 0.05 cm above and below
  std::vector<double> rq(im.H, 0);
  for (int y = 0; y < im.H; ++y) { for (int x = xa; x <= xb; ++x) rq[y] += im.green(x, y); rq[y] /= (xb - xa + 1); }
  const int d = std::max(2, int(0.05 * sc));
  double best = -1e9;
  for (int y = clampy(R.cy0 - 0.2 * sc); y <= clampy(R.cy0 + 0.2 * sc); ++y) {
    if (y - d < 0 || y + d >= im.H) continue;
    const double v = rq[y] - 0.5 * (rq[y - d] + rq[y + d]);
    if (v > best) { best = v; R.hRow = y; }
  }
  // vertical line: column profile of q in the card rows (without the horizontal line), minus its running mean
  const int ex = std::max(2, int(0.04 * sc));
  const int ya = clampy(R.hRow - 0.3 * sc), yb = clampy(R.hRow + 0.3 * sc);
  auto profile = [&](int y0, int y1, int excl) {
    std::vector<double> C(im.W, 0), Ch(im.W, 0);
    for (int x = 0; x < im.W; ++x) {
      int n = 0;
      for (int y = y0; y <= y1; ++y) if (std::abs(y - R.hRow) > excl) { C[x] += im.green(x, y); ++n; }
      if (n) C[x] /= n;
    }
    const int w = std::max(3, int(0.1 * sc));
    for (int x = 0; x < im.W; ++x) {
      double m = 0; int n = 0;
      for (int k = x - w; k <= x + w; ++k) if (k >= 0 && k < im.W) { m += C[k]; ++n; }
      Ch[x] = C[x] - m / n;
    }
    return Ch;
  };
  auto peak = [&](const std::vector<double>& Ch, double lo, double hi) {
    int xm = clampx(lo);
    for (int x = clampx(lo); x <= clampx(hi); ++x) if (Ch[x] > Ch[xm]) xm = x;
    const int hw = std::max(1, int(0.02 * sc));
    double sw = 0, sx = 0;
    for (int k = xm - hw; k <= xm + hw; ++k) if (k >= 0 && k < im.W && Ch[k] > 0) { sw += Ch[k]; sx += Ch[k] * k; }
    return sw > 0 ? sx / sw : double(xm);
  };
  const std::vector<double> Cv = profile(ya, yb, ex);
  R.xCross = peak(Cv, R.cx0 - 0.12 * sc, R.cx0 + 0.12 * sc);
  // inner circle: crossings left and right in the rows just off the horizontal line
  const std::vector<double> Cc = profile(clampy(R.hRow - 0.1 * sc), clampy(R.hRow + 0.1 * sc), std::max(2, int(0.05 * sc)));
  R.xL = peak(Cc, R.xCross - 0.4 * sc, R.xCross - 0.12 * sc);
  R.xR = peak(Cc, R.xCross + 0.12 * sc, R.xCross + 0.4 * sc);
  R.xCircle = 0.5 * (R.xL + R.xR);
}

void DrawPage(TCanvas* c, const TString& file, const Result& R, int W, int H)
{
  c->Clear();
  TPad* p1 = new TPad("p1", "", 0.02, 0.2, 0.98, 0.92);
  p1->SetMargin(0, 0, 0, 0); p1->Draw(); p1->cd();
  TASImage* a = new TASImage(file); a->Draw("x");
  c->cd();
  TPad* p2 = new TPad("p2", "", 0, 0, 1, 1);
  p2->SetFillStyle(4000); p2->SetFrameFillStyle(4000);
  p2->SetMargin(0.02, 0.02, 0.2, 0.08); p2->Draw(); p2->cd();
  TH2F* fr = new TH2F(Form("fr_%s", R.pic.Data()),
                      Form("runs %s: tape %.2f cm, KVC %.1f mm", R.runs.Data(), R.reading, R.pos), 10, 0, W, 10, 0, H);
  fr->SetStats(0);
  fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetLabelSize(0);
  fr->GetXaxis()->SetTickLength(0); fr->GetYaxis()->SetTickLength(0);
  fr->Draw("AH");
  TLine* lt = nullptr; TLine* lc = nullptr;
  for (size_t i = 0; i < R.tx.size(); ++i) {
    const bool cm = ((R.tk[i] - R.cmPhase) % 5 + 5) % 5 == 0;
    TLine* l = new TLine(R.tx[i], H - R.y0 + 0.1 * H, R.tx[i], H - R.y0 + (cm ? 0.06 : 0.02) * H);
    l->SetLineColor(cm ? kBlue : kOrange + 7); l->SetLineWidth(cm ? 3 : 2); l->Draw();
    if (cm) lc = l; else lt = l;
  }
  TLine* lx = new TLine(R.xCross, 0.02 * H, R.xCross, H - R.hRow + 0.05 * H);
  lx->SetLineColor(kRed); lx->SetLineWidth(1); lx->SetLineStyle(2); lx->Draw();
  TMarker* mm = new TMarker(R.xCircle, H - R.hRow, 29); mm->SetMarkerColor(kMagenta); mm->SetMarkerSize(2); mm->Draw();
  TMarker* ml = new TMarker(R.xL, H - R.hRow, 24); ml->SetMarkerColor(kMagenta); ml->SetMarkerSize(1.5); ml->Draw();
  TMarker* mr = new TMarker(R.xR, H - R.hRow, 24); mr->SetMarkerColor(kMagenta); mr->SetMarkerSize(1.5); mr->Draw();
  TLegend* lg = new TLegend(0.05, 0.02, 0.95, 0.18);
  lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0);
  if (lt) lg->AddEntry(lt, Form("2 mm ticks (%d, %.1f px/cm)", int(R.tx.size()), R.B), "l");
  if (lc) lg->AddEntry(lc, Form("cm ticks (fit rms %.2f px)", R.rms), "l");
  lg->AddEntry(lx, Form("crosshair x = %.1f px", R.xCross), "l");
  lg->AddEntry(ml, "inner circle crossings", "p");
  lg->AddEntry(mm, Form("inner circle midpoint (%.1f mm)", R.posCircle), "p");
  lg->Draw();
  c->cd();
}

}  // namespace kvc

void kvc_position(const char* table = "kvc-pictures.txt", const char* picdir = "pictures",
                  const char* out = "result/kvc_position")
{
  using namespace kvc;
  gROOT->SetBatch(kTRUE);
  gStyle->SetTitleFontSize(0.03);
  gStyle->SetTitleBorderSize(0);
  gStyle->SetPaperSize(20, 20);
  gSystem->mkdir(gSystem->DirName(out), kTRUE);
  std::vector<Result> res;
  std::vector<std::pair<int, int>> sizes;
  std::ifstream in(table); std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line); std::string pic; Result R;
    is >> pic >> R.refX >> R.refCm >> R.cx0 >> R.cy0;
    R.pic = pic;
    TString t = R.pic; t.ReplaceAll("kvc_run", ""); t.ReplaceAll("_zoom", ""); t.ReplaceAll(".jpg", "");
    R.runs = Form("%d-%d", TString(t(0, 5)).Atoi(), TString(t(6, 5)).Atoi());
    Img im = Load(Form("%s/%s", picdir, pic.c_str()));
    Tape(im, R); Card(im, R);
    R.reading = (R.xCross - R.A) / R.B;
    res.push_back(R); sizes.push_back({im.W, im.H});
  }
  // positions relative to the first picture (runs 2213-2276, 250 mm)
  const Result& ref = res.front();
  for (auto& R : res) {
    R.pos = 250. + 10. * (R.reading - ref.reading);
    R.posCircle = 250. + 10. * ((R.xCircle - R.A) / R.B - (ref.xCircle - ref.A) / ref.B);
  }
  FILE* fo = fopen(Form("%s.txt", out), "w");
  fprintf(fo, "# kvc-position.C: runs, picture, ticks, px/cm, fit rms [px], crosshair x [px], tape reading [cm],"
              " KVC position [mm] (2213-2276 = 250), from the inner circle midpoint [mm]\n");
  for (auto& R : res)
    fprintf(fo, "%-10s %-28s %3d %7.2f %5.2f %7.1f %8.3f %7.1f %7.1f\n", R.runs.Data(), R.pic.Data(),
            int(R.tx.size()), R.B, R.rms, R.xCross, R.reading, R.pos, R.posCircle);
  fclose(fo);
  gSystem->Exec(Form("cat %s.txt", out));
  // PDF
  TCanvas* c = new TCanvas("c", "", 800, 800);
  const TString pdf = Form("%s.pdf", out), tmp = Form("%s_pages", out);
  gSystem->mkdir(tmp, kTRUE);
  TString pages;
  auto addPage = [&](const TString& name) {  // canvas -> PNG -> one PDF page
    const TString png = tmp + "/" + name + ".png", pp = tmp + "/" + name + ".pdf";
    c->Print(png);
    gSystem->Exec(Form("convert %s -quality 90 -compress jpeg %s", png.Data(), pp.Data()));
    pages += " " + pp;
  };
  // summary: KVC position per picture
  const int n = res.size();
  c->Clear(); c->SetMargin(0.15, 0.04, 0.2, 0.08); c->SetGrid(0, 1);
  TH1F* h = new TH1F("h", "KVC position from the pictures (2213-2276 = 250 mm)", n, 0, n);
  h->SetStats(0); h->SetLineColor(0);
  for (int i = 0; i < n; ++i) h->GetXaxis()->SetBinLabel(i + 1, res[i].runs);
  h->GetXaxis()->LabelsOption("v"); h->GetXaxis()->SetLabelSize(0.035);
  h->GetYaxis()->SetTitle("KVC position [mm]");
  h->GetYaxis()->SetTitleOffset(1.6); h->GetYaxis()->SetTitleSize(0.035); h->GetYaxis()->SetLabelSize(0.035);
  h->SetMinimum(195); h->SetMaximum(260);
  h->Draw("HIST");
  TGraph* g = new TGraph();
  for (int i = 0; i < n; ++i) g->SetPoint(i, i + 0.5, res[i].pos);
  g->SetMarkerStyle(20); g->SetMarkerColor(kRed); g->SetMarkerSize(1.3); g->Draw("P");
  TLegend* lg = new TLegend(0.55, 0.82, 0.92, 0.9); lg->SetBorderSize(0); lg->SetFillStyle(0);
  lg->AddEntry(g, "crosshair on the tape", "p"); lg->Draw();
  addPage("s0");
  c->SetGrid(0, 0);
  for (size_t i = 0; i < res.size(); ++i) {
    DrawPage(c, Form("%s/%s", picdir, res[i].pic.Data()), res[i], sizes[i].first, sizes[i].second);
    addPage(Form("p%02d", int(i) + 1));
  }
  gSystem->Exec(Form("pdfunite %s %s && rm -rf %s", pages.Data(), pdf.Data(), tmp.Data()));
}

