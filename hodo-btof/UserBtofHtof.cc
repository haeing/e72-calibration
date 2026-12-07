// -*- C++ -*-
// BtofCheck with HTOF: BHT x BH2 x HTOF times, to see whether beam particles
// reach HTOF at a fixed time (three-counter time resolution).
// Tree btof: events with one BH2 entry in T0_Time and an HTOF hit.
//   btof = BHT CMeanTime - BH2 CTime0 (as HodoAnalyzer::Btof0)
// Histograms: Btof_vs_BhtSeg, Btof_vs_Bh2Seg (BH2 MeanTime in T0_Time).
// Tree btof (only events with a pion-like pair: BH2 MeanTime in T0_Time and
// |btof| < kPionSave, to keep the output small): per hit entry the U/D
// leading time before (t) and after (ct) the HDPHC walk correction and the dE
// used for it (BHT: from TOT; BH2: from ADC), so the walk can be refit
// offline. btof pairs are rebuilt offline from bhtCT and bh2CTime0.

#include "VEvent.hh"

#include <vector>

#include <TMath.h>
#include <TString.h>

#include "BH2Hit.hh"
#include "ConfMan.hh"
#include "DetectorID.hh"
#include "EventAnalyzer.hh"
#include "FiberHit.hh"
#include "HodoAnalyzer.hh"
#include "HodoHit.hh"
#include "HodoParamMan.hh"
#include "HodoPHCMan.hh"
#include "HodoRawHit.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "UserParamMan.hh"

#include "UnpackerManager.hh"

namespace
{
const auto& gUnpacker = hddaq::unpacker::GUnpacker::get_instance();
const auto& gUser = UserParamMan::GetInstance();

TTree* tree;
const Double_t kPionSave = 2.; // [ns]
Bool_t pionLike;
struct Event
{
  UInt_t run_number;
  UInt_t event_number;
  std::vector<Double_t> trig_pat;
  Int_t nhBht;
  Int_t nhBh2;
  // BHT entries
  std::vector<Int_t>    bhtSeg;
  std::vector<Float_t>  bhtTU, bhtTD, bhtCTU, bhtCTD, bhtDeU, bhtDeD;
  // BH2 entries
  std::vector<Int_t>    bh2Seg;
  std::vector<Float_t>  bh2TU, bh2TD, bh2CTU, bh2CTD, bh2DeU, bh2DeD,
    bh2MeanTime, bh2CTime0;
  // HTOF entries
  Int_t nhHtof;
  std::vector<Int_t>    htofSeg;
  std::vector<Float_t>  htofTU, htofTD, htofMT, htofCMT, htofDe, htofDeU, htofDeD;
};
Int_t nBh2OnTime;
Event event;
}

//_____________________________________________________________________________
Bool_t
ProcessBegin()
{
  event.run_number = gUnpacker.get_run_number();
  event.event_number = gUnpacker.get_event_number();
  event.trig_pat.clear();
  event.nhBht = 0;
  event.nhBh2 = 0;
  pionLike = false;
  event.bhtSeg.clear();
  for(auto v: {&event.bhtTU, &event.bhtTD, &event.bhtCTU, &event.bhtCTD,
        &event.bhtDeU, &event.bhtDeD, &event.bh2TU, &event.bh2TD, &event.bh2CTU,
        &event.bh2CTD, &event.bh2DeU, &event.bh2DeD, &event.bh2MeanTime,
        &event.bh2CTime0})
    v->clear();
  event.bh2Seg.clear();
  event.nhHtof = 0;
  event.htofSeg.clear();
  for(auto v: {&event.htofTU, &event.htofTD, &event.htofMT, &event.htofCMT,
        &event.htofDe, &event.htofDeU, &event.htofDeD})
    v->clear();
  nBh2OnTime = 0;
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessNormal()
{
  using root::HF1;
  using root::HF2;

  RawData rawData;
  rawData.DecodeHits("TriggerFlag");
  for(const auto& hit: rawData.GetHodoRawHC("TriggerFlag"))
    event.trig_pat.push_back(hit->SegmentId());
  rawData.DecodeHits("BHT");
  rawData.DecodeHits("BH2");
  rawData.DecodeHits("HTOF");

  HodoAnalyzer hodoAna(rawData);
  hodoAna.DecodeHits<FiberHit>("BHT");
  hodoAna.DecodeHits<BH2Hit>("BH2");
  hodoAna.DecodeHits("HTOF", false); // no clustering: one entry per segment
  for(Int_t i=0, n=hodoAna.GetNHits("HTOF"); i<n; ++i){
    const auto& hit = hodoAna.GetHit("HTOF", i);
    if(!hit) continue;
    ++event.nhHtof;
    for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
      event.htofSeg.push_back(hit->SegmentId());
      event.htofTU.push_back(hit->GetTUp(j));
      event.htofTD.push_back(hit->GetTDown(j));
      event.htofMT.push_back(hit->MeanTime(j));
      event.htofCMT.push_back(hit->CMeanTime(j));
      event.htofDe.push_back(hit->DeltaE());
      event.htofDeU.push_back(hit->GetAUp());
      event.htofDeD.push_back(hit->GetADown());
    }
  }

  struct BhtEntry { Int_t seg; Double_t cmt; };
  std::vector<BhtEntry> bht;
  for(Int_t i=0, n=hodoAna.GetNHits("BHT"); i<n; ++i){
    const auto& hit = hodoAna.GetHit<FiberHit>("BHT", i);
    if(!hit) continue;
    ++event.nhBht;
    for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
      bht.push_back({hit->SegmentId(), hit->CMeanTime(j)});
      event.bhtSeg.push_back(hit->SegmentId());
      event.bhtTU.push_back(hit->GetTUp(j));
      event.bhtTD.push_back(hit->GetTDown(j));
      event.bhtCTU.push_back(hit->GetCTUp(j));
      event.bhtCTD.push_back(hit->GetCTDown(j));
      event.bhtDeU.push_back(hit->GetDeltaEHighGain(HodoRawHit::kUp, j));
      event.bhtDeD.push_back(hit->GetDeltaEHighGain(HodoRawHit::kDown, j));
    }
  }
  for(Int_t i=0, n=hodoAna.GetNHits("BH2"); i<n; ++i){
    const auto& hit = hodoAna.GetHit<BH2Hit>("BH2", i);
    if(!hit) continue;
    ++event.nhBh2;
    const Int_t seg2 = hit->SegmentId();
    for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
      const Double_t mt  = hit->MeanTime(j);
      const Double_t ct0 = hit->CTime0(j);
      const Bool_t inT0 = gUser.IsInRange("T0_Time", mt);
      if(inT0) ++nBh2OnTime;
      event.bh2Seg.push_back(seg2);
      event.bh2TU.push_back(hit->GetTUp(j));
      event.bh2TD.push_back(hit->GetTDown(j));
      event.bh2CTU.push_back(hit->GetCTUp(j));
      event.bh2CTD.push_back(hit->GetCTDown(j));
      event.bh2DeU.push_back(hit->UDeltaE(0));
      event.bh2DeD.push_back(hit->DDeltaE(0));
      event.bh2MeanTime.push_back(mt);
      event.bh2CTime0.push_back(ct0);
      for(const auto& b: bht){
        const Double_t btof = b.cmt - ct0;
        if(inT0){
          if(TMath::Abs(btof) < kPionSave) pionLike = true;
          HF1("Btof_All", btof);
          HF2("Btof_vs_BhtSeg", b.seg, btof);
          HF2("Btof_vs_Bh2Seg", seg2, btof);
        }
      }
    }
  }
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessEnd()
{
  if(nBh2OnTime == 1 && event.nhBh2 == 1 && event.nhHtof > 0) tree->Fill();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{
  root::HB1("Btof_All;btof [ns];combinations", 1000, -50., 50.);
  root::HB2("Btof_vs_BhtSeg;BHT segment;btof [ns]",
            NumOfSegBHT, -0.5, NumOfSegBHT-0.5, 800, -20., 20.);
  root::HB2("Btof_vs_Bh2Seg;BH2 segment;btof [ns]",
            NumOfSegBH2, -0.5, NumOfSegBH2-0.5, 800, -20., 20.);

  root::HB2("HtofCMT_vs_Seg;HTOF segment;HTOF CMeanTime - BH2 CTime0 [ns]",
            NumOfSegHTOF, -0.5, NumOfSegHTOF-0.5, 600, -30., 30.);
  tree = new TTree("btof", "BHT x BH2 x HTOF");
  tree->Branch("run_number", &event.run_number);
  tree->Branch("event_number", &event.event_number);
  tree->Branch("trig_pat", &event.trig_pat);
  tree->Branch("nhBht", &event.nhBht);
  tree->Branch("nhBh2", &event.nhBh2);
  tree->Branch("bhtSeg", &event.bhtSeg);
  tree->Branch("bhtTU", &event.bhtTU);
  tree->Branch("bhtTD", &event.bhtTD);
  tree->Branch("bhtCTU", &event.bhtCTU);
  tree->Branch("bhtCTD", &event.bhtCTD);
  tree->Branch("bhtDeU", &event.bhtDeU);
  tree->Branch("bhtDeD", &event.bhtDeD);
  tree->Branch("bh2Seg", &event.bh2Seg);
  tree->Branch("bh2TU", &event.bh2TU);
  tree->Branch("bh2TD", &event.bh2TD);
  tree->Branch("bh2CTU", &event.bh2CTU);
  tree->Branch("bh2CTD", &event.bh2CTD);
  tree->Branch("bh2DeU", &event.bh2DeU);
  tree->Branch("bh2DeD", &event.bh2DeD);
  tree->Branch("bh2MeanTime", &event.bh2MeanTime);
  tree->Branch("bh2CTime0", &event.bh2CTime0);
  tree->Branch("nhHtof", &event.nhHtof);
  tree->Branch("htofSeg", &event.htofSeg);
  tree->Branch("htofTU", &event.htofTU);
  tree->Branch("htofTD", &event.htofTD);
  tree->Branch("htofMT", &event.htofMT);
  tree->Branch("htofCMT", &event.htofCMT);
  tree->Branch("htofDe", &event.htofDe);
  tree->Branch("htofDeU", &event.htofDeU);
  tree->Branch("htofDeD", &event.htofDeD);
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    (InitializeParameter<HodoParamMan>("HDPRM")) &&
    (InitializeParameter<HodoPHCMan>("HDPHC")) &&
    (InitializeParameter<UserParamMan>("USER"));
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
