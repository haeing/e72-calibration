// Per-wire timing check of BLC1 (and BLC2) planes: for hits with drift time in the steep XT region, the signed unbiased
// distance residual d - XT(dt) per wire, converted to a time offset dt0 = residual / (dXT/dt). Prints per-plane wire spread
// (rms of per-wire medians); optional btof0 window [blo, bhi] selects the beam particle and writes per-wire offsets to <out>.txt for a DCTDC-style correction.
#include <fstream>
#include <sstream>
#include <map>
#include <TFile.h>
#include <TChain.h>
#include <TGraph.h>
#include <TMatrixDSym.h>
#include <TMath.h>
#include <TObjString.h>
void xt_wire(const char* files,const char* geo,const char* xt,const char* det,const char* out,double tlo=15,double thi=70,double blo=-1e9,double bhi=1e9,double minhits=300){
  struct P{ std::string nm; double z,ta; }; std::vector<P> G; { std::ifstream in(geo); std::string l; while(std::getline(in,l)){ if(l.empty()||l[0]=='#') continue; std::istringstream is(l); int id; P p; double x,y,z,r1,r2,L; is>>id>>p.nm>>x>>y>>z>>p.ta>>r1>>r2>>L; p.z=L; if(is&&p.nm.rfind(det,0)==0) G.push_back(p);} }
  const bool in=std::string(det)=="BLC1"; const char* sfx=in?"BcIn":"BcOut";
  TChain t("k18"); for(auto o:*TString(files).Tokenize(" ")) t.Add(((TObjString*)o)->String());
  std::vector<std::vector<double>> *pl=0,*rs=0,*dt=0,*wi=0,*wp=0,*sh=0,*hz=0; std::vector<double>* chi=0; double btof=0;
  t.SetBranchAddress("btof0",&btof); t.SetBranchAddress(Form("pl%s",sfx),&pl); t.SetBranchAddress(Form("rs%s",sfx),&rs); t.SetBranchAddress(Form("dt%s",sfx),&dt); t.SetBranchAddress(Form("wi%s",sfx),&wi); t.SetBranchAddress(Form("wp%s",sfx),&wp); t.SetBranchAddress(Form("sh%s",sfx),&sh); t.SetBranchAddress(Form("hz%s",sfx),&hz); t.SetBranchAddress(Form("chisqr%s",sfx),&chi);
  TFile fx(xt); std::map<std::string,std::vector<double>> R; // key: plane name + wire
  const Long64_t N=std::min<Long64_t>(t.GetEntries(),600000);
  for(Long64_t e=0;e<N;++e){ t.GetEntry(e); if(!pl||pl->empty()||(*chi)[0]>10||btof<blo||btof>bhi) continue; auto& Pp=(*pl)[0]; const int n=Pp.size(); if(n<12) continue;
    std::vector<int> gi(n,-1); for(int k=0;k<n;++k){ double b=1; for(size_t i=0;i<G.size();++i) if(std::fabs(G[i].z-(*hz)[0][k])<b){ b=std::fabs(G[i].z-(*hz)[0][k]); gi[k]=i; } } if(std::count(gi.begin(),gi.end(),-1)) continue;
    TMatrixDSym A(4); std::vector<std::array<double,4>> g(n); for(int k=0;k<n;++k){ const double tt=G[gi[k]].ta*TMath::DegToRad(), z=(*hz)[0][k]; g[k]={std::cos(tt),std::cos(tt)*z,std::sin(tt),std::sin(tt)*z}; for(int a=0;a<4;++a) for(int b=0;b<4;++b) A(a,b)+=g[k][a]*g[k][b]; }
    double det2; A.Invert(&det2); if(det2==0) continue;
    for(int k=0;k<n;++k){ const double T=(*dt)[0][k]; if(T<tlo||T>thi) continue; double h=0; for(int a=0;a<4;++a) for(int b=0;b<4;++b) h+=g[k][a]*A(a,b)*g[k][b]; if(h>0.95) continue;
      const double s=(*sh)[0][k], w=(*wp)[0][k], r=(*rs)[0][k]; const double d=((s>=w)?1:-1)*((s-r/(1-h))-w);
      const std::string chn=G[gi[k]].nm.substr(0,5); const int wire=int((*wi)[0][k]); const int p=int(Pp[k]);
      auto* xg=(TGraph*)fx.Get(Form("%s_Hit_DriftFunction_plane%d%s",chn.c_str(),p,wire<16?"-w0-15":"-w16-31")); if(!xg) xg=(TGraph*)fx.Get(Form("%s_Hit_DriftFunction_plane%d",chn.c_str(),p));
      const double x0=xg->Eval(T,nullptr,"S"), sl=(xg->Eval(T+2,nullptr,"S")-xg->Eval(T-2,nullptr,"S"))/4; if(sl<=0.005) continue;
      R[Form("%s %d %d",G[gi[k]].nm.c_str(),p,wire)].push_back((d-x0)/sl); } }
  std::ofstream fo(Form("%s.txt",out)); std::map<std::string,std::vector<double>> per; std::map<std::string,int> nw;
  for(auto& [k,v]:R){ if(v.size()<minhits) continue; std::sort(v.begin(),v.end()); const double med=v[v.size()/2]; std::istringstream is(k); std::string nm; int p,w; is>>nm>>p>>w; fo<<nm<<" "<<p<<" "<<w<<" "<<med<<" "<<v.size()<<"\n"; per[nm].push_back(med); }
  for(auto& [nm,v]:per){ double m=0,s=0; for(auto x:v) m+=x; m/=v.size(); for(auto x:v) s+=(x-m)*(x-m); s=std::sqrt(s/v.size()); auto mm=std::minmax_element(v.begin(),v.end()); printf("%-10s wires %2zu  per-wire time offset: mean %+5.2f rms %4.2f ns  (min %+5.2f max %+5.2f)\n",nm.c_str(),v.size(),m,s,*mm.first,*mm.second); }
  fflush(stdout); }
