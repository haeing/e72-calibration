// BLC1/BLC2 XT (drift time -> drift length) refit from K18 test-bin hit dumps, K-beam events only.
// inputs: space-separated "file:blo:bhi" entries (btof0 window per file, so runs with different K peaks can be combined).
// For each hit: unbiased track position s_trk = s_hit - r/(1-h) (h: leverage of the 4-parameter straight-line fit),
// signed distance on the hit side d = sgn(s_hit - wp)*(s_trk - wp). Per chamber/plane/half (w0-15, w16-31): Gaussian peak of
// d in 2 ns bins -> XT points; old XT kept below 0.5 mm (folded-distance bias), blended to 0.8 mm; halves with < 12 fitted
// bins keep the old XT; 3-bin smoothing, monotonic, clamped to [0, 1.05*max(old XT)]; bins with < minbin entries keep
// the old XT shifted to join. All BLC1+BLC2 half and full-plane graphs are replaced in a copy of the old DCDRFT file
// (full-plane graph = average of the halves); other detectors are copied unchanged.
#include <fstream>
#include <set>
#include <map>
#include <sstream>
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraph.h>
#include <TKey.h>
#include <TNamed.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TMatrixDSym.h>
#include <TMath.h>
#include <TObjString.h>
struct PlX{ std::string nm; double z,ta; };
void xt_fit2(const char* inputs,const char* geo,const char* oldxt,const char* newxt,const char* out,const char* note,const char* label,double minbin=150){
  gStyle->SetOptStat(0);
  const char* CHS[4]={"BLC1a","BLC1b","BLC2a","BLC2b"};
  std::map<std::string,TH2D*> H; auto key=[&](int c,int p,int hf){ return std::string(Form("%s_Hit_DriftFunction_plane%d%s",CHS[c],p,hf?"-w16-31":"-w0-15")); };
  const int NB=110; const double T0=-10, T1=210;
  for(int c=0;c<4;++c) for(int p=0;p<8;++p) for(int hf=0;hf<2;++hf){ auto k=key(c,p,hf); H[k]=new TH2D(("h_"+k).c_str(),"",NB,T0,T1,300,-1.,5.); }
  for(int det=0;det<2;++det){ const std::string dn=det?"BLC2":"BLC1"; const char* sfx=det?"BcOut":"BcIn";
    std::vector<PlX> G; { std::ifstream in(geo); std::string l; while(std::getline(in,l)){ if(l.empty()||l[0]=='#') continue; std::istringstream is(l); int id; PlX p; double x,y,z,r1,r2,L; is>>id>>p.nm>>x>>y>>z>>p.ta>>r1>>r2>>L; p.z=L; if(is&&p.nm.rfind(dn,0)==0) G.push_back(p);} }
    for(auto o:*TString(inputs).Tokenize(" ")){ TString s=((TObjString*)o)->String(); auto* parts=s.Tokenize(":"); TString fn=((TObjString*)parts->At(0))->String(); const double blo=((TObjString*)parts->At(1))->String().Atof(), bhi=((TObjString*)parts->At(2))->String().Atof();
      TFile f(fn); auto* t=(TTree*)f.Get("k18"); std::vector<std::vector<double>> *pl=0,*rs=0,*dt=0,*wi=0,*wp=0,*sh=0,*hz=0; std::vector<double>* chi=0; double btof=0;
      t->SetBranchAddress("btof0",&btof); t->SetBranchAddress(Form("pl%s",sfx),&pl); t->SetBranchAddress(Form("rs%s",sfx),&rs); t->SetBranchAddress(Form("dt%s",sfx),&dt); t->SetBranchAddress(Form("wi%s",sfx),&wi); t->SetBranchAddress(Form("wp%s",sfx),&wp); t->SetBranchAddress(Form("sh%s",sfx),&sh); t->SetBranchAddress(Form("hz%s",sfx),&hz); t->SetBranchAddress(Form("chisqr%s",sfx),&chi);
      Long64_t used=0;
      for(Long64_t e=0;e<t->GetEntries();++e){ t->GetEntry(e); if(btof<blo||btof>bhi||!pl||pl->empty()||(*chi)[0]>10) continue; auto& P=(*pl)[0]; const int n=P.size(); if(n<12) continue;
        std::vector<int> gi(n,-1); for(int k=0;k<n;++k){ double b=1; for(size_t i=0;i<G.size();++i) if(std::fabs(G[i].z-(*hz)[0][k])<b){ b=std::fabs(G[i].z-(*hz)[0][k]); gi[k]=i; } } if(std::count(gi.begin(),gi.end(),-1)) continue;
        TMatrixDSym A(4); std::vector<std::array<double,4>> g(n); for(int k=0;k<n;++k){ const double tt=G[gi[k]].ta*TMath::DegToRad(), z=(*hz)[0][k]; g[k]={std::cos(tt),std::cos(tt)*z,std::sin(tt),std::sin(tt)*z}; for(int a=0;a<4;++a) for(int b=0;b<4;++b) A(a,b)+=g[k][a]*g[k][b]; }
        double dd; A.Invert(&dd); if(dd==0) continue; ++used;
        for(int k=0;k<n;++k){ double h=0; for(int a=0;a<4;++a) for(int b=0;b<4;++b) h+=g[k][a]*A(a,b)*g[k][b]; if(h>0.95) continue;
          const double s0=(*sh)[0][k], w=(*wp)[0][k], r=(*rs)[0][k]; const double d=((s0>=w)?1:-1)*((s0-r/(1-h))-w);
          const std::string chn=G[gi[k]].nm.substr(0,5); int c=-1; for(int i=0;i<4;++i) if(chn==CHS[i]) c=i; if(c<0) continue;
          H[key(c,int(P[k]),(*wi)[0][k]>=16)]->Fill((*dt)[0][k],d); } }
      printf("%s %s: K tracks used %lld\n",fn.Data(),dn.c_str(),used); fflush(stdout); } }
  TFile fo_old(oldxt); TFile fnw(newxt,"recreate"); std::map<std::string,TGraph*> NG; TFile fr(Form("%s.root",out),"recreate");
  TCanvas cv("c","",800,680); cv.SetCanvasSize(800,680); cv.SetMargin(0.13,0.12,0.12,0.09); const TString pdf=Form("%s.pdf",out); cv.Print(pdf+"[");
  for(int c=0;c<4;++c) for(int p=0;p<8;++p){ std::vector<TGraph*> halves;
    for(int hf=0;hf<2;++hf){ auto k=key(c,p,hf); auto* og=(TGraph*)fo_old.Get(k.c_str()); auto* h=H[k]; double ymax=0;
      const double ox0=og->GetX()[0], ox1=og->GetX()[og->GetN()-1]; auto oe=[&](double t){ return og->Eval(std::clamp(t,ox0,ox1),nullptr,"S"); }; for(int i=0;i<og->GetN();++i) ymax=std::max(ymax,og->GetY()[i]); // oe: no spline extrapolation outside the old graph
      std::vector<double> X,Y; int nfit=0; for(int b=1;b<=NB;++b){ const double tc=h->GetXaxis()->GetBinCenter(b); auto* py=h->ProjectionY("py",b,b); const double old=oe(tc);
        if(py->GetEntries()>=minbin){ const double m=py->GetBinCenter(py->GetMaximumBin()); py->Fit("gaus","Q0","",m-0.35,m+0.35); auto* fg=py->GetFunction("gaus"); double v=fg?fg->GetParameter(1):old; if(!fg||std::fabs(v-old)>1.0) v=std::nan(""); else ++nfit; X.push_back(tc); Y.push_back(v); }
        else { X.push_back(tc); Y.push_back(std::nan("")); } delete py; }
      for(size_t i=0;i<X.size();++i) if(std::isnan(Y[i])){ int j=-1; for(int d=1;d<(int)X.size()&&j<0;++d){ if(i>=(size_t)d&&!std::isnan(Y[i-d])) j=i-d; else if(i+d<X.size()&&!std::isnan(Y[i+d])) j=i+d; } Y[i]=oe(X[i])+(j>=0?Y[j]-oe(X[j]):0); }
      std::vector<double> S(Y); for(size_t i=1;i+1<Y.size();++i) S[i]=(Y[i-1]+Y[i]+Y[i+1])/3;
      // near the wire the hit-side signed distance is folded (biased by ~0.2 mm): keep the old XT below 0.5 mm, blend to the fit up to 0.8 mm
      for(size_t i=0;i<S.size();++i){ const double o=oe(X[i]); const double wgt=std::clamp((o-0.5)/0.3,0.,1.); S[i]=wgt*S[i]+(1-wgt)*o; }
      if(nfit<12) for(size_t i=0;i<S.size();++i) S[i]=oe(X[i]); // too few fitted bins (dead/weak half): keep old XT
      for(size_t i=0;i<S.size();++i){ S[i]=std::clamp(S[i],0.,1.05*ymax); if(i>0) S[i]=std::max(S[i],S[i-1]); }
      auto* ng=new TGraph(X.size(),X.data(),S.data()); ng->SetName(k.c_str()); ng->SetTitle(og->GetTitle()); NG[k]=ng; halves.push_back(ng);
      cv.Clear(); h->SetTitle(Form("%s %s plane%d %s: K-beam unbiased track distance vs drift time;Drift time [ns];Track distance from wire [mm]",label,CHS[c],p,hf?"w16-31":"w0-15")); h->GetYaxis()->SetRangeUser(-0.5,c<2?4.5:3.5); h->Draw("colz");
      og->SetLineColor(kRed+1); og->SetLineWidth(2); og->Draw("L same"); ng->SetLineColor(kBlack); ng->SetLineWidth(2); ng->SetLineStyle(2); ng->Draw("L same");
      auto* l=new TLegend(0.45,0.15,0.86,0.30); l->SetBorderSize(0); l->SetFillStyle(0); l->AddEntry(og,"current XT (run 3773)","l"); l->AddEntry(ng,"new XT","l"); l->Draw(); cv.Print(pdf); fr.cd(); h->Write(); ng->Write(); }
    std::vector<double> X(halves[0]->GetX(),halves[0]->GetX()+halves[0]->GetN()),Y(X.size()); for(size_t i=0;i<X.size();++i) Y[i]=0.5*(halves[0]->GetY()[i]+halves[1]->GetY()[i]);
    const std::string gname=Form("%s_Hit_DriftFunction_plane%d",CHS[c],p); auto* og=(TGraph*)fo_old.Get(gname.c_str()); auto* ng=new TGraph(X.size(),X.data(),Y.data()); ng->SetName(gname.c_str()); ng->SetTitle(og?og->GetTitle():gname.c_str()); NG[gname]=ng; }
  cv.Print(pdf+"]"); fr.Close();
  fnw.cd(); TIter it(fo_old.GetListOfKeys()); int nrep=0; for(TKey* k=(TKey*)it(); k; k=(TKey*)it()){ const std::string nm=k->GetName(); if(NG.count(nm)){ NG[nm]->Write(nm.c_str()); ++nrep; } else { auto* o=k->ReadObj(); fnw.cd(); o->Write(nm.c_str()); } }
  TNamed("xt_note",note).Write(); fnw.Close(); printf("replaced %d graphs -> %s\n",nrep,newxt); }
