// BcIn / BcOut / K18 (D5) tracking quality, old vs new BLC parameters, K-beam events of one period.
// inputs: space-separated "file:blo:bhi" (btof0 K window per run) for the old and the new parameter outputs.
// Efficiencies (K btof, BH2 hit): BcIn, BcOut track; K18 track given both; kbeamSel. Medians of chi2; core sigma of residuals;
// BcIn->BcOut mismatch at VO (test-bin branches; skipped if absent). Writes <out>.{pdf,root} and appends rows to <tsv>.
#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TObjString.h>
#include <TROOT.h>
struct Q{ const char* name; const char* expr; const char* sel; int nb; double lo,hi; const char* xt; bool logy; bool core; };
static double median(TH1* h){ double q=0.5,m=0; h->GetQuantiles(1,&m,&q); return m; }
static double core(TH1* h){ const double m=h->GetBinCenter(h->GetMaximumBin()), r=h->GetRMS(); h->Fit("gaus","Q0","",m-1.2*r,m+1.2*r); auto* f=h->GetFunction("gaus"); if(!f) return r; const double s=std::fabs(f->GetParameter(2)); h->Fit("gaus","Q0","",f->GetParameter(1)-1.5*s,f->GetParameter(1)+1.5*s); f=h->GetFunction("gaus"); return f?std::fabs(f->GetParameter(2)):s; }
void bc_quality(const char* period,const char* oldin,const char* newin,const char* out,const char* tsv){
  gStyle->SetOptStat(0); gROOT->SetBatch(true);
  std::vector<Q> qs={
    {"chi2BcIn","chisqrBcIn[0]","ntBcIn>0",200,0,10,"BcIn local track #chi^{2}/ndf",true,false},
    {"chi2BcOut","chisqrBcOut[0]","ntBcOut>0",200,0,10,"BcOut local track #chi^{2}/ndf",true,false},
    {"chi2K18","chisqrK18[0]","ntK18>0",200,0,20,"K18 track #chi^{2}/ndf",true,false},
    {"resBcIn","resBcIn[0][]","ntBcIn>0",200,-1.5,1.5,"BcIn local track hit residual [mm]",false,true},
    {"resBcOut","resBcOut[0][]","ntBcOut>0",200,-1.5,1.5,"BcOut local track hit residual [mm]",false,true},
    {"resK18BcIn","resK18BcIn[0][]","ntK18>0",200,-1.5,1.5,"K18 track BcIn hit residual [mm]",false,true},
    {"resK18BcOut","resK18BcOut[0][]","ntK18>0",200,-1.5,1.5,"K18 track BcOut hit residual [mm]",false,true},
    {"pk18","pk18[0]","ntK18>0",300,0.65,0.85,"K18 momentum [GeV/c]",false,false},
    {"dxVO","xpredVO[0]-x0BcOut[0]","ntK18>0&&ntBcIn>0&&ntBcOut>0",200,-15,15,"BcIn #rightarrow VO minus BcOut, x [mm]",false,true},
    {"dyVO","ypredVO[0]-y0BcOut[0]","ntK18>0&&ntBcIn>0&&ntBcOut>0",200,-25,25,"BcIn #rightarrow VO minus BcOut, y [mm]",false,true},
    {"duVO","1e3*(upredVO[0]-u0BcOut[0])","ntK18>0&&ntBcIn>0&&ntBcOut>0",200,-8,8,"BcIn #rightarrow VO minus BcOut, u [mrad]",false,true},
    {"dvVO","1e3*(vpredVO[0]-v0BcOut[0])","ntK18>0&&ntBcIn>0&&ntBcOut>0",200,-15,15,"BcIn #rightarrow VO minus BcOut, v [mrad]",false,true}};
  const char* vers[2]={"old","new"}; const char* ins[2]={oldin,newin};
  std::map<std::string,TH1D*> H; double eff[2][4]={{0}}; double den[2]={0,0}, den2[2]={0,0}; int nruns[2]={0,0};
  for(int v=0;v<2;++v){
    for(auto& q:qs){ auto* h=new TH1D(Form("%s_%s",q.name,vers[v]),"",q.nb,q.lo,q.hi); h->Sumw2(); H[std::string(q.name)+vers[v]]=h; }
    for(auto o:*TString(ins[v]).Tokenize(" ")){ TString s=((TObjString*)o)->String(); auto* p=s.Tokenize(":"); TString fn=((TObjString*)p->At(0))->String(); const double blo=((TObjString*)p->At(1))->String().Atof(), bhi=((TObjString*)p->At(2))->String().Atof();
      TFile f(fn); auto* t=(TTree*)f.Get("k18"); if(!t){ printf("no tree %s\n",fn.Data()); continue; } ++nruns[v];
      const TString K=Form("btof0>%f&&btof0<%f&&nhBh2Good>0",blo,bhi);
      den[v]+=t->GetEntries(K); eff[v][0]+=t->GetEntries(K+"&&ntBcIn>0"); eff[v][1]+=t->GetEntries(K+"&&ntBcOut>0");
      den2[v]+=t->GetEntries(K+"&&ntBcIn>0&&ntBcOut>0"); eff[v][2]+=t->GetEntries(K+"&&ntBcIn>0&&ntBcOut>0&&ntK18>0"); eff[v][3]+=t->GetEntries(K+"&&kbeamSel>0");
      const bool diag=t->GetBranch("xpredVO");
      for(auto& q:qs){ if(std::string(q.name).find("VO")!=std::string::npos&&!diag) continue; auto* h=H[std::string(q.name)+vers[v]]; gROOT->cd(); TH1D tmp("tmp","",q.nb,q.lo,q.hi);
        t->Draw(Form("%s>>tmp",q.expr),K+"&&"+q.sel,"goff"); h->Add(&tmp); } } }
  TCanvas c("c","",800,680); c.SetCanvasSize(800,680); c.SetMargin(0.13,0.05,0.12,0.09); TFile fr(Form("%s.root",out),"recreate"); const TString pdf=Form("%s.pdf",out); c.Print(pdf+"[");
  std::ofstream ft(tsv,std::ios::app);
  std::map<std::string,double> val[2];
  for(auto& q:qs){ auto* ho=H[std::string(q.name)+"old"]; auto* hn=H[std::string(q.name)+"new"]; if(ho->GetEntries()==0&&hn->GetEntries()==0) continue;
    for(int v=0;v<2;++v){ auto* h=v?hn:ho; val[v][q.name]=h->GetEntries()>0?(q.core?core(h):(std::string(q.name)=="pk18"?core(h):median(h))):std::nan(""); }
    for(auto* h:{ho,hn}) if(h->Integral()>0) h->Scale(1./h->Integral());
    c.Clear(); c.SetLogy(q.logy); ho->SetLineColor(kRed+1); hn->SetLineColor(kBlue+1); ho->SetLineWidth(2); hn->SetLineWidth(2);
    const char* stat=q.core?"core #sigma":(std::string(q.name)=="pk18"?"core #sigma":"median");
    ho->SetTitle(Form("%s K-beam: %s, old (run03773 DCTDC/XT) vs new BLC parameters;%s;Fraction",period,q.xt,q.xt)); ho->SetMaximum(std::max(ho->GetMaximum(),hn->GetMaximum())*(q.logy?3:1.15)); if(q.logy) ho->SetMinimum(1e-5);
    ho->Draw("hist"); hn->Draw("hist same");
    auto* l=new TLegend(0.60,0.74,0.94,0.89); l->SetBorderSize(0); l->SetFillStyle(0); l->AddEntry(ho,Form("old: %s %.3g",stat,val[0][q.name]),"l"); l->AddEntry(hn,Form("new: %s %.3g",stat,val[1][q.name]),"l"); l->Draw();
    c.Print(pdf); fr.cd(); ho->Write(); hn->Write(); }
  c.Print(pdf+"]"); fr.Close();
  for(int v=0;v<2;++v){ ft<<period<<"\t"<<vers[v]<<"\t"<<nruns[v]<<"\t"<<den[v]<<"\t"<<eff[v][0]/den[v]<<"\t"<<eff[v][1]/den[v]<<"\t"<<eff[v][2]/den2[v]<<"\t"<<eff[v][3]/den[v];
    for(auto& q:qs) ft<<"\t"<<(val[v].count(q.name)?val[v][q.name]:std::nan("")); ft<<"\n";
    printf("%s %s runs %d nK %.0f effBcIn %.4f effBcOut %.4f effK18 %.4f kbeamSel %.4f |",period,vers[v],nruns[v],den[v],eff[v][0]/den[v],eff[v][1]/den[v],eff[v][2]/den2[v],eff[v][3]/den[v]);
    for(auto& q:qs) printf(" %s %.3f",q.name,val[v].count(q.name)?val[v][q.name]:std::nan("")); printf("\n"); } }
