// BLC DCTDC p0 figures: drift-time shift per wire of the new parameters relative to DCTdcParam_run03773
// (dt = (p0_old - p0_new) * p1, i.e. the change of every hit time of that wire), from the beam-time structure tables
// (struct2_<period>.txt + period chamber offsets) and the per-run chamber offsets (summary.tsv of make_dctdc_iter2.py).
// Pages: per beam time and chamber, dt vs wire for the 8 planes; per chamber, the per-run chamber offset vs run (broken run axis, gaps between beam times hatched);
// 2025 Nov BLC2b U1 w0-15 per-run half offset. Writes <out>.{pdf,root}.
#include <fstream>
#include <sstream>
#include <map>
#include <TFile.h>
#include <TGraph.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TH1F.h>
#include <TGaxis.h>
#include <TBox.h>
void dctdc_plot(const char* dir,const char* summary,const char* out){
  gStyle->SetOptStat(0);
  const char* CH[4]={"BLC1a","BLC1b","BLC2a","BLC2b"}; const char* PL[8]={"U1","UP1","V1","VP1","U2","UP2","V2","VP2"};
  const char* PER[3]={"2025nov","2026apr","2026nov"}; const char* PERT[3]={"2025 Nov","2026 Apr","2026 Nov"};
  const int col[8]={kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,kOrange+1,kCyan+2,kGray+1}; const int mk[8]={20,21,22,23,24,25,26,32};
  TCanvas c("c","",800,680); c.SetCanvasSize(800,680); c.SetMargin(0.13,0.05,0.14,0.09);
  auto ax=[](TAxis* x,TAxis* y){ for(auto* a:{x,y}){ a->SetTitleSize(0.045); a->SetLabelSize(0.04); } x->SetTitleOffset(1.25); y->SetTitleOffset(1.25); }; TFile fr(Form("%s.root",out),"recreate"); const TString pdf=Form("%s.pdf",out); c.Print(pdf+"[");
  for(int p=0;p<3;++p){
    std::ifstream in(Form("%s/struct2_%s.txt",dir,PER[p])); std::string l; std::getline(in,l); std::map<std::string,double> G;
    { std::istringstream is(l.substr(l.find("period global:")+14)); std::string kv; while(is>>kv){ auto e=kv.find('='); G[kv.substr(0,e)]=std::stod(kv.substr(e+1)); } }
    std::map<std::string,std::vector<double>> V; while(std::getline(in,l)){ std::istringstream is(l); std::string ch; int pl,w; double v; is>>ch>>pl>>w>>v; auto& x=V[ch+"_"+std::to_string(pl)]; x.resize(32); x[w]=v+G[ch]; }
    for(int c4=0;c4<4;++c4){ c.Clear(); TMultiGraph mg; auto* lg=new TLegend(0.14,0.70,0.94,0.89); lg->SetNColumns(4); lg->SetBorderSize(0); lg->SetFillStyle(0);
      for(int pl=0;pl<8;++pl){ auto& x=V[std::string(CH[c4])+"_"+std::to_string(pl)]; auto* g=new TGraph(); for(int w=0;w<32;++w) g->SetPoint(w,w,x[w]); g->SetMarkerStyle(mk[pl]); g->SetMarkerColor(col[pl]); g->SetLineColor(col[pl]); g->SetMarkerSize(0.9);
        g->SetName(Form("dt_%s_%s_%s",PER[p],CH[c4],PL[pl])); mg.Add(g,"PL"); lg->AddEntry(g,PL[pl],"pl"); fr.cd(); g->Write(); }
      mg.SetTitle(Form("%s %s: drift-time shift per wire, new DCTDC (K-beam, beam-time structure + median chamber offset) minus run03773;Wire;#Deltat [ns]",PERT[p],CH[c4]));
      mg.Draw("A"); mg.GetXaxis()->SetLimits(-1,32); mg.SetMinimum(-14); mg.SetMaximum(c4<2?18:10); mg.GetHistogram()->SetTitleSize(0.025); ax(mg.GetXaxis(),mg.GetYaxis()); lg->Draw(); c.Print(pdf); } }
  // per-run chamber offsets
  std::ifstream sm(summary); std::string l; std::getline(sm,l); struct R{ int run; std::string p; double nk,g[4]; bool ok; std::string half; }; std::vector<R> rs;
  while(std::getline(sm,l)){ std::istringstream is(l); R r; is>>r.run>>r.p>>r.nk>>r.g[0]>>r.g[1]>>r.g[2]>>r.g[3]; std::string src; is>>src; r.ok=(src=="run"); is>>r.half; rs.push_back(r); }
  std::sort(rs.begin(),rs.end(),[](const R& a,const R& b){ return a.run<b.run; });
  // broken run axis: each beam time gets its own run-number axis, the gaps between them are hatched bands
  struct Seg{ double lo,hi,w; }; const Seg SG[3]={{2200,2810,540},{3760,3790,200},{4300,4600,260}}; const double GAP=40;
  auto xmap=[&](double run){ double o=0; for(int k=0;k<3;++k){ if(run<=SG[k].hi+1e-9||k==2) return o+(run-SG[k].lo)/(SG[k].hi-SG[k].lo)*SG[k].w; o+=SG[k].w+GAP; } return o; };
  double XT=0; for(int k=0;k<3;++k) XT+=SG[k].w; XT+=2*GAP;
  for(int c4=0;c4<4;++c4){ c.Clear(); const double y0=c4<2?-3:-4, y1=c4<2?9:4;
    auto* fr0=new TH1F(Form("frame_%d",c4),Form("%s: chamber drift-time offset per run (relative to run03773, added to the wire structure), %zu runs;Run;Chamber offset [ns]",CH[c4],rs.size()),100,0,XT);
    fr0->SetMinimum(y0); fr0->SetMaximum(y1); ax(fr0->GetXaxis(),fr0->GetYaxis()); fr0->GetXaxis()->SetLabelSize(0); fr0->GetXaxis()->SetTickLength(0); fr0->SetLineColor(kWhite); fr0->Draw("HIST");
    double o=0; for(int k=0;k<3;++k){ auto* a=new TGaxis(o,y0,o+SG[k].w,y0,SG[k].lo,SG[k].hi,k==0?506:503,""); a->SetLabelSize(0.035); a->SetLabelFont(42); a->SetNoExponent(true);
      if(k==0) a->ChangeLabel(-1,-1,0); if(k==1){ a->ChangeLabel(1,-1,0); a->ChangeLabel(3,-1,0); a->ChangeLabel(-1,-1,0); } if(k==2){ a->ChangeLabel(1,-1,0); a->ChangeLabel(-1,-1,0); } a->Draw(); // no labels at the breaks
      o+=SG[k].w; if(k<2){ auto* b=new TBox(o,y0,o+GAP,y1); b->SetFillStyle(3354); b->SetFillColor(kGray+1); b->SetLineColor(kGray+1); b->Draw(); o+=GAP; } }
    auto* lg=new TLegend(0.14,0.76,0.94,0.89); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0);
    const int pc[3]={kBlue+1,kGreen+2,kRed+1};
    for(int p=0;p<3;++p){ auto* g=new TGraph(); auto* gp=new TGraph(); auto* gr=new TGraph(); auto* grp=new TGraph();
      for(auto& r:rs){ if(r.p!=PER[p]) continue; (r.ok?g:gp)->SetPoint((r.ok?g:gp)->GetN(),xmap(r.run),r.g[c4]); (r.ok?gr:grp)->SetPoint((r.ok?gr:grp)->GetN(),r.run,r.g[c4]); }
      g->SetMarkerStyle(20); g->SetMarkerSize(0.6); g->SetMarkerColor(pc[p]); gp->SetMarkerStyle(24); gp->SetMarkerSize(0.8); gp->SetMarkerColor(pc[p]);
      g->Draw("P"); if(gp->GetN()) gp->Draw("P");
      lg->AddEntry(g,Form("%s (run K offset)",PERT[p]),"p"); if(gp->GetN()) lg->AddEntry(gp,Form("%s (< 1000 K: beam-time value)",PERT[p]),"p");
      gr->SetName(Form("glob_%s_%s",CH[c4],PER[p])); grp->SetName(Form("glob_%s_%s_noK",CH[c4],PER[p])); fr.cd(); gr->Write(); grp->Write(); } // stored vs run number
    lg->Draw(); c.RedrawAxis(); c.Print(pdf); }
  { c.Clear(); auto* g=new TGraph(); for(auto& r:rs){ if(r.p!="2025nov"||r.half.empty()) continue; auto e=r.half.find('='); g->SetPoint(g->GetN(),r.run,std::stod(r.half.substr(e+1))); }
    g->SetName("blc2b_u1_w0_15"); g->SetMarkerStyle(20); g->SetMarkerSize(0.6); g->SetTitle("2025 Nov BLC2b U1 w0-15: per-run half offset relative to the chamber (replaces the beam-time mean);Run;#Deltat [ns]"); g->Draw("AP"); g->GetHistogram()->SetTitleSize(0.025); ax(g->GetXaxis(),g->GetYaxis()); g->GetXaxis()->SetNoExponent(true); fr.cd(); g->Write(); c.Print(pdf); }
  c.Print(pdf+"]"); fr.Close(); }
