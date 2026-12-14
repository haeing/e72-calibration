// BLC plane resolution from local-track residuals: biased r and unbiased r/(1-h_ii) (hat-matrix leverage of the 4-parameter
// straight-line fit s = (x+u z)cos(t) + (y+v z)sin(t), equal weights), sigma = sqrt(sigma_biased*sigma_unbiased) (core Gaussian).
// Hit z is recovered from the dumped track position (tx = X0 + U0 z), plane / tilt from DCGEO. Per plane and vs drift length.
// Writes <out>.{pdf,root}: per-chamber pages of sigma vs plane and sigma vs drift length.
#include <fstream>
#include <sstream>
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TMatrixDSym.h>
#include <TMath.h>
#include <TH1F.h>
struct Pl{ int id; std::string nm; double z,ta,res; };
std::vector<Pl> ReadGeo(const char* g){ std::vector<Pl> v; std::ifstream in(g); std::string l; while(std::getline(in,l)){ if(l.empty()||l[0]=='#') continue; std::istringstream is(l); Pl p; double x,y,ra1,ra2,L; is>>p.id>>p.nm>>x>>y>>p.z>>p.ta>>ra1>>ra2>>L>>p.res; if(!is) continue; p.z=L; if(p.nm.rfind("BLC",0)==0) v.push_back(p);} return v; }
double CoreSigma(TH1* h){ if(h->GetEntries()<100) return 0; double q[3],pp[3]={0.16,0.5,0.84}; h->GetQuantiles(3,q,pp); const double w=0.5*(q[2]-q[0]); h->Fit("gaus","Q0","",q[1]-1.5*w,q[1]+1.5*w); if(!h->GetFunction("gaus")) return 0.; return h->GetFunction("gaus")->GetParameter(2); }
void blc_res(const char* f,const char* geo,const char* tag,const char* out,double zvo=-1299.815,double blo=-1e9,double bhi=1e9){
  gStyle->SetOptStat(0); auto G=ReadGeo(geo); TFile ff(f); TTree* t=(TTree*)ff.Get("k18");
  std::vector<std::vector<double>> *rI=0,*dI=0,*xI=0,*yI=0,*rO=0,*dO=0,*xO=0,*yO=0; std::vector<double> *x0i=0,*u0i=0,*y0i=0,*v0i=0,*x0o=0,*u0o=0,*y0o=0,*v0o=0,*chi=0; std::vector<double>* ch2=0;
  t->SetBranchAddress("rsBcIn",&rI); t->SetBranchAddress("dlBcIn",&dI); t->SetBranchAddress("txBcIn",&xI); t->SetBranchAddress("tyBcIn",&yI);
  t->SetBranchAddress("rsBcOut",&rO); t->SetBranchAddress("dlBcOut",&dO); t->SetBranchAddress("txBcOut",&xO); t->SetBranchAddress("tyBcOut",&yO);
  t->SetBranchAddress("x0BcIn",&x0i); t->SetBranchAddress("u0BcIn",&u0i); t->SetBranchAddress("y0BcIn",&y0i); t->SetBranchAddress("v0BcIn",&v0i);
  t->SetBranchAddress("x0BcOut",&x0o); t->SetBranchAddress("u0BcOut",&u0o); t->SetBranchAddress("y0BcOut",&y0o); t->SetBranchAddress("v0BcOut",&v0o);
  t->SetBranchAddress("chisqrBcIn",&chi); t->SetBranchAddress("chisqrBcOut",&ch2); double btof=0; t->SetBranchAddress("btof0",&btof); // optional btof0 window [blo,bhi] selects the beam particle
  const int NP=G.size(); std::vector<TH1D*> hb(NP),hu(NP); std::vector<std::vector<TH1D*>> hbd(NP),hud(NP); const int ND=8;
  TFile fo(Form("%s.root",out),"recreate");
  for(int i=0;i<NP;++i){ hb[i]=new TH1D(Form("b_%s",G[i].nm.c_str()),"",400,-2,2); hu[i]=new TH1D(Form("u_%s",G[i].nm.c_str()),"",400,-2,2); for(int d=0;d<ND;++d){ hbd[i].push_back(new TH1D(Form("b_%s_%d",G[i].nm.c_str(),d),"",400,-2,2)); hud[i].push_back(new TH1D(Form("u_%s_%d",G[i].nm.c_str(),d),"",400,-2,2)); } }
  auto dlmax=[&](int i){ return G[i].nm.rfind("BLC1",0)==0?4.0:2.5; };
  const Long64_t N=std::min<Long64_t>(t->GetEntries(),400000); std::vector<int> nfail(2,0);
  for(Long64_t e=0;e<N;++e){ t->GetEntry(e); if(rI->empty()||btof<blo||btof>bhi) continue;
    for(int io=0;io<2;++io){ auto& R=io?(*rO)[0]:(*rI)[0]; auto& D=io?(*dO)[0]:(*dI)[0]; auto& X=io?(*xO)[0]:(*xI)[0]; auto& Y=io?(*yO)[0]:(*yI)[0];
      if((io?(*ch2)[0]:(*chi)[0])>10) continue;
      const double u=io?(*u0o)[0]:(*u0i)[0], v=io?(*v0o)[0]:(*v0i)[0]; const double x0=io?(*x0o)[0]-u*zvo:(*x0i)[0], y0=io?(*y0o)[0]-v*zvo:(*y0i)[0];
      const int n=R.size(); std::vector<int> pi(n,-1);
      for(int k=0;k<n;++k){ const double z=std::fabs(u)>std::fabs(v)?(X[k]-x0)/u:(Y[k]-y0)/v; double best=3; for(int i=0;i<NP;++i){ if((io==1)!=(G[i].nm.rfind("BLC2",0)==0)) continue; if(std::fabs(G[i].z-z)<best){best=std::fabs(G[i].z-z); pi[k]=i;} } }
      if(std::count(pi.begin(),pi.end(),-1)){ ++nfail[io]; continue; }
      TMatrixDSym A(4); std::vector<std::array<double,4>> g(n); for(int k=0;k<n;++k){ const double tt=G[pi[k]].ta*TMath::DegToRad(), z=G[pi[k]].z; g[k]={std::cos(tt),std::cos(tt)*z,std::sin(tt),std::sin(tt)*z}; for(int a=0;a<4;++a) for(int b=0;b<4;++b) A(a,b)+=g[k][a]*g[k][b]; }
      double det; A.Invert(&det); if(det==0) continue;
      for(int k=0;k<n;++k){ double h=0; for(int a=0;a<4;++a) for(int b=0;b<4;++b) h+=g[k][a]*A(a,b)*g[k][b]; if(h>0.98) continue; const int i=pi[k]; hb[i]->Fill(R[k]); hu[i]->Fill(R[k]/(1-h));
        const int d=std::max(0,std::min(ND-1,int(D[k]/dlmax(i)*ND))); hbd[i][d]->Fill(R[k]); hud[i][d]->Fill(R[k]/(1-h)); } } }
  printf("[%s] z-match failures BcIn %d BcOut %d\n",tag,nfail[0],nfail[1]);
  // per chamber summary
  TCanvas c("c","",800,680); c.SetCanvasSize(800,680); c.SetMargin(0.14,0.04,0.12,0.09); const TString pdf=Form("%s.pdf",out); c.Print(pdf+"[");
  for(const char* chn:{"BLC1a","BLC1b","BLC2a","BLC2b"}){
    auto* gp=new TGraph(); gp->SetName(Form("sigma_plane_%s",chn)); auto* gpb=new TGraph(); auto* gpu=new TGraph(); std::vector<TGraph*> gd; int k=0;
    printf("[%s] %s plane: sigma_b / sigma_u -> sigma (DCGEO Res)\n",tag,chn);
    for(int i=0;i<NP;++i){ if(G[i].nm.rfind(chn,0)!=0) continue; const double sb=CoreSigma(hb[i]), su=CoreSigma(hu[i]), s=std::sqrt(sb*su);
      printf("   %-10s %.3f / %.3f -> %.3f mm (%.3f) n %.0f\n",G[i].nm.c_str(),sb,su,s,G[i].res,hb[i]->GetEntries()); gp->SetPoint(k,k+1,1e3*s); gpb->SetPoint(k,k+1,1e3*sb); gpu->SetPoint(k,k+1,1e3*su); ++k;
      auto* g=new TGraph(); g->SetName(Form("sigma_dl_%s",G[i].nm.c_str())); for(int d=0;d<ND;++d){ const double b=CoreSigma(hbd[i][d]), u=CoreSigma(hud[i][d]); if(b>0&&u>0) g->SetPoint(g->GetN(),(d+0.5)*dlmax(i)/ND,1e3*std::sqrt(b*u)); } gd.push_back(g); fo.cd(); g->Write(); }
    fo.cd(); gp->Write();
    c.Clear(); auto* fr=c.DrawFrame(0.5,0,8.5,450); fr->SetTitle(Form("%s plane resolution, %s;Plane (U1 UP1 V1 VP1 U2 UP2 V2 VP2);Resolution [#mum]",chn,tag)); fr->GetYaxis()->SetTitleOffset(1.4);
    for(auto [g,col,st]:std::vector<std::tuple<TGraph*,int,int>>{{gpb,kGray+1,24},{gpu,kAzure+1,25},{gp,kRed+1,20}}){ g->SetMarkerStyle(st); g->SetMarkerColor(col); g->SetMarkerSize(1.3); g->Draw("P same"); }
    auto* l=new TLegend(0.17,0.72,0.6,0.89); l->SetBorderSize(0); l->SetFillStyle(0); l->AddEntry(gpb,"biased residual #sigma","p"); l->AddEntry(gpu,"unbiased residual #sigma","p"); l->AddEntry(gp,"#sqrt{#sigma_{b}#sigma_{u}}","p"); l->Draw(); c.Print(pdf);
    c.Clear(); fr=c.DrawFrame(0,0,std::string(chn).rfind("BLC1",0)==0?4.0:2.5,600); fr->SetTitle(Form("%s resolution vs drift length, %s;Drift length [mm];Resolution #sqrt{#sigma_{b}#sigma_{u}} [#mum]",chn,tag)); fr->GetYaxis()->SetTitleOffset(1.4);
    auto* l2=new TLegend(0.17,0.66,0.6,0.89); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.03); const char* nmP[8]={"U1","UP1","V1","VP1","U2","UP2","V2","VP2"}; int cols[8]={kBlack,kRed+1,kAzure+1,kGreen+2,kOrange+7,kMagenta+1,kCyan+2,kGray+1};
    for(size_t j=0;j<gd.size();++j){ gd[j]->SetMarkerStyle(20+j%4); gd[j]->SetMarkerColor(cols[j]); gd[j]->SetLineColor(cols[j]); gd[j]->Draw("LP same"); l2->AddEntry(gd[j],nmP[j],"lp"); } l2->Draw(); c.Print(pdf); }
  c.Print(pdf+"]"); fo.Close(); fflush(stdout); }
