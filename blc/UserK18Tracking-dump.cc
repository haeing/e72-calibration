#include <TMatrixDSym.h>
#include <TVectorD.h>
// -*- C++ -*-

#include "VEvent.hh"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <set>
#include <vector>

#include <TString.h>
#include <TMinuit.h>
#include <TMath.h>
#include <TVector3.h>

#include "BH2Hit.hh"
#include "ConfMan.hh"
#include "DCAnalyzer.hh"
#include "DCDriftParamMan.hh"
#include "DCGeomMan.hh"
#include "DCHit.hh"
#include "DCLTrackHit.hh"
#include "DCLocalTrack.hh"
#include "DCRawHit.hh"
#include "D5FieldMan.hh"
#include "DCTdcCalibMan.hh"
#include "DetectorID.hh"
#include "EventAnalyzer.hh"
#include "FiberHit.hh"
#include "FieldMan.hh"
#include "HSTrack.hh"
#include "HistTools.hh"
#include "HodoAnalyzer.hh"
#include "HodoHit.hh"
#include "HodoParamMan.hh"
#include "HodoPHCMan.hh"
#include "HodoRawHit.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "RungeKuttaUtilities.hh"
#include "ThreeVector.hh"
#include "TransferMatrixMan.hh"
#include "UserParamMan.hh"

#include <UnpackerConfig.hh>
#include <UnpackerManager.hh>
#include <UnpackerXMLReadDigit.hh>

namespace
{
const auto& gUser = UserParamMan::GetInstance();
const auto& gGeom = DCGeomMan::GetInstance();
const auto& gUnpacker = hddaq::unpacker::GUnpacker::get_instance();
// non-const ref: CalcBLC1toBLC2 is a non-const method
auto& gTM = TransferMatrixMan::GetInstance();
const auto& gD5 = D5FieldMan::GetInstance();

using seg_t = std::vector<Double_t>;
using tdc_t = std::vector<std::vector<Double_t>>;
TTree* tree;

// number of TMinuit fit parameters (x, u, y, v, dp)
const Int_t    kNParam   = 5;
// transfer matrix order (1 = linear, 2 = with D5Matrix2nd corrections)
const Int_t    kMatrixOrder = 2;
// matrix reference planes (fixed): entrance VI = BLC1a/b pair center
// (BcIn frame origin), exit VO = BLC2a/b pair center (1300 mm upstream
// of FF in the BcOut frame) [mm]
const Double_t kZVI = 0.;
const Double_t kZVO = -1299.815;
// HS RK start state: true = BcOut (BLC2-only) local track at the VO plane (position and angle), momentum from the
// K18 fit; false = the K18 transfer-matrix fit state fit.vo. The matrix fit pulls the VO angle toward the BLC1
// prediction (v about 0.8, u about 0.9 of the BLC2 local angle), which the TPC beam hits do not follow.
const Bool_t kHSStartFromBcOut = true;
// max local tracks per side used in the combinatorial fit
const Int_t    kMaxNTrack = 10;
// BH2 segment geometry (BH2SegCenter, BH2SegWidth): DetectorID.hh.
// A track matches a slab if |x - center| < width/2 + kBh2XMargin and
// |y| < kBh2YHalf at the BH2 z (x, y relative to the DCGEO BH2 center).
const Double_t kBh2XMargin = 1.0;
const Double_t kBh2XAcc    = BH2SegWidth/2. + kBh2XMargin;
const Double_t kBh2YHalf   = 50.0;
const Double_t kNoMatchDx  = -9999.;
// K-beam selection (kbeam* branches, wiki K-Beam-Normalization):
// BLC track - K-timed BH2 segment center window [mm]; |y| < kBh2YHalf
const Double_t kKbeamDx    = 12.0;
// BAC aerogel radiator full size (x, y) [mm], DetSize_E72_0 BacRadiator;
// the BH2 and BAC centers (x, z) come from DCGEO
const Double_t kBacXSize  = 115.0;
const Double_t kBacYSize  = 115.0;

// RK through the SHS field map, as in HSTrack: the map and RK work in the
// HypTPC frame, the K18 fit in the DCGEO global (FF) frame
const Double_t kRKStepZ = 10.;  // [mm]
const Int_t    kRKMaxStep = 1000;
// RK q = kShsMapChargeSign * charge / p (same convention as HSTrack)
const Double_t kShsMapChargeSign = -1.;

// RK-propagate the fitted VO state (global frame, z = kZVO) through the SHS
// field to each global z in zGlobal (ascending), returning global positions.
// False if a plane is not reached.
Bool_t
PropagateToPlanes(const Double_t vo[4], Double_t p, Int_t charge,
                  const std::vector<Double_t>& zGlobal,
                  std::vector<ThreeVector>& posGlobal)
{
  posGlobal.assign(zGlobal.size(),
                   ThreeVector(TMath::QuietNaN(), TMath::QuietNaN(),
                               TMath::QuietNaN()));
  if(p <= 0. || (charge != 1 && charge != -1)) return false;
  const ThreeVector pos0 =
    gGeom.Global2LocalPos("HypTPC", ThreeVector(vo[0], vo[2], kZVO));
  const ThreeVector dir0 =
    gGeom.Global2LocalDir("HypTPC", ThreeVector(vo[1], vo[3], 1.));
  if(TMath::Abs(dir0.z()) < 1.e-12) return false;
  std::vector<Double_t> zLocal;
  for(const auto& z : zGlobal)
    zLocal.push_back(gGeom.Global2LocalPos("HypTPC",
                                           ThreeVector(0., 0., z)).z());
  const RKCordParameter ini(pos0, dir0.x()/dir0.z(), dir0.y()/dir0.z(),
                            kShsMapChargeSign*charge/p);
  RKTrajectoryPoint prev(ini,
                         1., 0., 0., 0., 0.,
                         0., 1., 0., 0., 0.,
                         0., 0., 1., 0., 0.,
                         0., 0., 0., 1., 0.,
                         0.);
  std::size_t ip = 0;
  for(Int_t istep=0; istep<kRKMaxStep && ip<zLocal.size(); ++istep){
    const RKTrajectoryPoint next = RK::PropagateOnce(kRKStepZ, prev);
    const ThreeVector pos1 = prev.PositionInGlobal();
    const ThreeVector pos2 = next.PositionInGlobal();
    while(ip<zLocal.size() &&
          (pos1.z() - zLocal[ip])*(pos2.z() - zLocal[ip]) <= 0.){
      const Double_t denom = pos2.z() - pos1.z();
      if(TMath::Abs(denom) < 1.e-9) break;
      const Double_t f = (zLocal[ip] - pos1.z())/denom;
      ThreeVector pos = pos1 + f*(pos2 - pos1);
      pos.SetZ(zLocal[ip]);
      posGlobal[ip] = gGeom.Local2GlobalPos("HypTPC", pos);
      ++ip;
    }
    prev = next;
  }
  return ip == zLocal.size();
}

// slab whose center is nearest to x; -1 / NumOfSegBH2 outside the row
Int_t
Bh2SegFromX(Double_t x)
{
  if(x < BH2SegCenter[0] - BH2SegWidth/2.) return -1;
  if(x > BH2SegCenter[NumOfSegBH2-1] + BH2SegWidth/2.) return NumOfSegBH2;
  Int_t best = 0;
  for(Int_t i=1; i<NumOfSegBH2; ++i)
    if(TMath::Abs(x - BH2SegCenter[i]) < TMath::Abs(x - BH2SegCenter[best]))
      best = i;
  return best;
}

// per-hit data handed to the TMinuit fcn
struct FitHit
{
  Double_t z;     // hit z in the local tracking frame [mm]
  Double_t tilt;  // wire tilt angle [rad]
  Double_t s;     // measured local hit position [mm]
  Double_t reso;  // resolution [mm]
};

// globals for the TMinuit fcn
std::vector<FitHit> g_blc1_hits;  // BLC1 hits, track defined at VI plane
std::vector<FitHit> g_blc2_hits;  // BLC2 hits, track defined at VO plane

// Frames: BcIn quantities (xin...) are in the BcIn frame (VI at z = 0);
// xout/x0BcOut/px..pz and the BH2/BAC positions are in the DCGEO global
// frame (FF reference, VO at z = kZVO); the HS virtual-plane branches
// (xvpHS...zvpHS, pxvpHS...) are in the HypTPC frame (HypTPC center z = 0,
// target z = -143), as HSTrack and the SHS field map use it.
//
// K18 tracks are all exclusive BcIn-BcOut pairs, selected greedily
// from the best chisqrK18 combination; a local track can join only
// one K18 track. All per-track quantities below are indexed by
// the K18 track (best chisqrK18 first).
struct Event
{
UInt_t run_number;
UInt_t event_number;
beam::EBeamFlag beam_flag;
tdc_t trig_flag;
seg_t trig_pat;

// BHT/BAC raw TDC (all hits, no window), as used by beam_flag
// (USER BHT_TDC_Pi/K, BAC_TDC)
seg_t    bhtRawSeg;
tdc_t    bhtRawTdcU;  // raw leading TDC, up
tdc_t    bhtRawTdcD;  // raw leading TDC, down
seg_t    bacRawSeg;
tdc_t    bacRawTdc;   // raw leading TDC
seg_t    bacRawAdc;
// BHT (calibrated hits; window = USER BHT_Time on CMeanTime)
Int_t    nhBht;       // segments with any hit
Int_t    nhBhtGood;   // segments with a hit in the BHT_Time window
seg_t    bhtSeg;
tdc_t    bhtCTime;    // CMeanTime per multi-hit entry [ns]
// BH2 (calibrated hits; window = USER T0_Time on MeanTime, as Time0())
Int_t    nhBh2;
Int_t    nhBh2Good;
seg_t    bh2Seg;
tdc_t    bh2MeanTime; // MeanTime per entry [ns]
tdc_t    bh2CTime0;   // CTime0 per entry [ns]
tdc_t    bh2DeltaE;
// HodoAnalyzer beam timing (NaN if no good BH2/BHT cluster)
Double_t time0;
Double_t time0Seg;
Double_t btof0;
Double_t btof0Seg;
// every BHT (CMeanTime) x BH2 (CTime0) multi-hit combination, no window:
// btof = BHT CMeanTime - BH2 CTime0. btof0 above keeps only the |btof|-
// smallest one, which picks an accidental pion hit next to a kaon.
std::vector<Double_t> btofAll;
std::vector<Int_t>    btofBhtSeg;
std::vector<Int_t>    btofBh2Seg;
std::vector<Double_t> btofBh2MeanTime; // to apply T0_Time offline

Int_t    ntBcIn;
Int_t    ntBcOut;
Int_t    ntK18;
// local-tracking quality of the paired BcIn/BcOut DCLocalTracks
seg_t chisqrBcIn;   // local reduced chisqr
seg_t chisqrBcOut;
tdc_t resBcIn;      // local-track residuals [mm]
tdc_t resBcOut;
// combined K18 momentum fit
seg_t chisqrK18;    // reduced chisqr (chisqr/ndf)
std::vector<Int_t> ndfK18;
tdc_t resK18BcIn;   // hit residuals at the fit params [mm]
tdc_t resK18BcOut;
seg_t delta;        // dp = (p - p0)/p0 fraction
seg_t pk18;         // |p| [GeV/c]
seg_t px;
seg_t py;
seg_t pz;
// fitted state at the entrance plane (VI)
seg_t xin;
seg_t yin;
seg_t uin;
seg_t vin;
// fitted state at VO (matrix output with fitted dp)
seg_t xout;
seg_t yout;
seg_t uout;
seg_t vout;
// measured BcOut local track at the VO plane
seg_t x0BcOut;
seg_t y0BcOut;
seg_t u0BcOut;
seg_t v0BcOut;
// diagnostic: BcIn local track at VI and its matrix prediction at VO with the fitted delta (BLC1 only)
seg_t x0BcIn, y0BcIn, u0BcIn, v0BcIn;
seg_t xpredVO, ypredVO, upredVO, vpredVO;
// diagnostic: BLC1a (local z<0) / BLC1b (z>0) separate fits of the BcIn hits, at the chamber centre z (zc1a, zc1b):
// free fit (x, u, y, v) and position-only fit with the full BcIn angle fixed (px, py); NaN if not enough hits
seg_t zc1a, x1a, u1a, y1a, v1a, px1a, py1a, nh1a;
seg_t zc1b, x1b, u1b, y1b, v1b, px1b, py1b, nh1b;
// diagnostic: per-hit BcIn / BcOut plane id, residual, drift length, track local x and y at the hit
tdc_t plBcIn, rsBcIn, dlBcIn, txBcIn, tyBcIn, plBcOut, rsBcOut, dlBcOut, txBcOut, tyBcOut;
// diagnostic for XT calibration: per-hit drift time, wire id, wire position, local hit position, z
tdc_t dtBcIn, wiBcIn, wpBcIn, shBcIn, hzBcIn, dtBcOut, wiBcOut, wpBcOut, shBcOut, hzBcOut;
// K18 track (fitted VO state) RK-propagated through the SHS field to the
// DCGEO BH2 and BAC z (global frame); NaN and bh2SegCalc = -2 if RK did not
// reach them
std::vector<Int_t> rkStatusBeam;
seg_t xBh2;                      // global x, y at the BH2 z [mm]
seg_t yBh2;
std::vector<Int_t> bh2SegCalc;   // slab the track points to (-1 / NumOfSegBH2 outside)
std::vector<Int_t> bh2MatchSeg;  // nearest good BH2 hit segment, -1 if none
seg_t dxBh2;                     // xBh2 - global center of bh2MatchSeg [mm]
std::vector<Int_t> bh2Match;     // 1 if |dx| < kBh2XAcc and |y| < kBh2YHalf

// K-beam selection, filled for every event (not only the K-beam trigger).
// Select K-beam events with the trigger bit of the run (TRIG-D-PS, trig_pat 19)
// and then use these flags; f_K = N(kbeamK == 1)/N(trigger),
// eps_BLC = N(kbeamTrack >= 0)/N(kbeamK == 1).
//  kbeamK      1: true K = at least one BHT x BH2 pair (btofAll) with
//                 BH2 MeanTime in USER T0_Time and btof in USER KBEAM_BtofK
//                 (K peak of the beam momentum +- 4 sigma, with the per-run
//                 BHT offsets the K peak does not move between runs)
//              0: no such pair; -1: USER has no KBEAM_BtofK (not judged)
//  kbeamBtof   btof of the K-timed pair nearest to the window center [ns]
//              (NaN if kbeamK != 1)
//  kbeamKSeg   BH2 segments of the K-timed pairs (unique)
//  kbeamTrack  K18 track index (same order as the per-track branches) of
//              the track nearest to a kbeamKSeg segment center at BH2, if
//              rkStatusBeam == 1, |yBh2| < 50 mm and |dx| < 12 mm; else -1
//  kbeamDx     xBh2 - BH2SegCenter of that nearest track (also outside the
//              12 mm window, for the window figure) [mm]; NaN if no track
//              with rkStatusBeam == 1 and |yBh2| < 50 mm or kbeamK != 1
//  kbeamNTrack number of K18 tracks within the 12 mm window (> 1: ambiguous)
//  kbeamInBac  1 if the kbeamTrack track crosses the BAC radiator face (inBac,
//              DCGEO BAC center, 115 x 115 mm); 0 otherwise or no kbeamTrack
//  kbeamBacHit number of BAC TDC hits in USER BAC_TDC, the in-time window of
//              the BAC signal of a beam pion (other BAC peaks are not counted)
//  kbeamSel    1: selected beam K-: kbeamK == 1, kbeamTrack >= 0,
//              kbeamInBac == 1 and kbeamBacHit == 0; 0 otherwise;
//              -1 if kbeamK == -1
Int_t    kbeamK;
Double_t kbeamBtof;
std::vector<Int_t> kbeamKSeg;
Int_t    kbeamTrack;
Double_t kbeamDx;
Int_t    kbeamNTrack;
Int_t    kbeamInBac;
Int_t    kbeamBacHit;
Int_t    kbeamSel;
// same RK to the BAC z; inBac = 1 inside the radiator face
seg_t xBac;                      // global x, y at the BAC z [mm]
seg_t yBac;
std::vector<Int_t> inBac;

// HSTrack RK from VO through the SHS field (HypTPC frame, see above)
std::vector<Int_t> rkStatusHS;
tdc_t xvpHS;
tdc_t yvpHS;
tdc_t zvpHS;
tdc_t uvpHS;
tdc_t vvpHS;
tdc_t pvpHS;
tdc_t pxvpHS;
tdc_t pyvpHS;
tdc_t pzvpHS;
};
Event event;

// one BcIn-BcOut combination fitted through the D5 matrix
struct K18Fit
{
  Int_t    ibcin;
  Int_t    ibcout;
  Double_t chisqr;  // reduced
  Int_t    ndf;
  Double_t par[kNParam];  // {xin, uin, yin, vin, delta}
  Double_t vo[4];         // {xout, uout, yout, vout}
  std::vector<Double_t> res1;
  std::vector<Double_t> res2;
};

//_____________________________________________________________________________
// chi2 = sum of BLC1 residuals (at VI) + BLC2 residuals (propagated to VO)
void
K18FitFCN(Int_t& /*npar*/, Double_t* /*gin*/, Double_t& f,
          Double_t* par, Int_t /*flag*/)
{
  const Double_t xin = par[0];
  const Double_t uin = par[1];
  const Double_t yin = par[2];
  const Double_t vin = par[3];
  const Double_t dp  = par[4];

  Double_t chisqr = 0.;

  // BLC1: straight line defined at the VI plane (z = kZVI)
  for(const auto& h : g_blc1_hits){
    Double_t dz   = h.z - kZVI;
    Double_t xcal = xin + uin*dz;
    Double_t ycal = yin + vin*dz;
    Double_t scal = xcal*TMath::Cos(h.tilt) + ycal*TMath::Sin(h.tilt);
    Double_t res  = (h.s - scal)/h.reso;
    chisqr += res*res;
  }

  // propagate VI -> VO through the D5 transfer matrix
  Double_t parblc1[kNParam] = {xin, uin, yin, vin, dp};
  Double_t parblc2[kNParam] = {0., 0., 0., 0., 0.};
  gTM.CalcBLC1toBLC2(parblc1, parblc2, kMatrixOrder);
  const Double_t x_vo = parblc2[0], u_vo = parblc2[1];
  const Double_t y_vo = parblc2[2], v_vo = parblc2[3];

  // BLC2: matrix output is the state at the VO plane (z = kZVO)
  for(const auto& h : g_blc2_hits){
    Double_t dz2  = h.z - kZVO;
    Double_t xcal = x_vo + u_vo*dz2;
    Double_t ycal = y_vo + v_vo*dz2;
    Double_t scal = xcal*TMath::Cos(h.tilt) + ycal*TMath::Sin(h.tilt);
    Double_t res  = (h.s - scal)/h.reso;
    chisqr += res*res;
  }

  f = chisqr;
}

//_____________________________________________________________________________
void
FillFitHits(const DCLocalTrack* track, std::vector<FitHit>& out)
{
  out.clear();
  for(Int_t i=0, n=track->GetNHit(); i<n; ++i){
    const DCLTrackHit* h = track->GetHit(i);
    FitHit fh;
    fh.z    = h->GetZ();
    fh.tilt = h->GetTiltAngle()*TMath::DegToRad();
    fh.s    = h->GetLocalHitPos();
    fh.reso = h->GetResolution();
    out.push_back(fh);
  }
}

//_____________________________________________________________________________
// fit one BcIn-BcOut combination; true if MIGRAD converged
Bool_t
DoK18Fit(const DCLocalTrack* blc1, const DCLocalTrack* blc2, K18Fit& fit)
{
  FillFitHits(blc1, g_blc1_hits);
  FillFitHits(blc2, g_blc2_hits);

  fit.ndf = (Int_t)(g_blc1_hits.size()+g_blc2_hits.size()) - kNParam;
  if(fit.ndf <= 0) return false;

  // initial parameters: BLC1 local track drifted to the VI plane
  const Double_t xin0 = blc1->GetX0() + blc1->GetU0()*kZVI;
  const Double_t yin0 = blc1->GetY0() + blc1->GetV0()*kZVI;

  TMinuit minuit(kNParam);
  minuit.SetPrintLevel(-1);
  minuit.SetFCN(K18FitFCN);
  minuit.DefineParameter(0, "x",  xin0,           0.1,   0., 0.);
  minuit.DefineParameter(1, "u",  blc1->GetU0(),  0.001, 0., 0.);
  minuit.DefineParameter(2, "y",  yin0,           0.1,   0., 0.);
  minuit.DefineParameter(3, "v",  blc1->GetV0(),  0.001, 0., 0.);
  minuit.DefineParameter(4, "dp", 0.,             0.001, 0., 0.);

  Double_t arglist[2] = {1000., 1.};
  Int_t ierflg = 0;
  minuit.mnexcm("MIGRAD", arglist, 2, ierflg);
  if(ierflg != 0) return false;

  Double_t err;
  for(Int_t i=0; i<kNParam; ++i)
    minuit.GetParameter(i, fit.par[i], err);

  Double_t fmin, fedm, errdef;
  Int_t npari, nparx, istat;
  minuit.mnstat(fmin, fedm, errdef, npari, nparx, istat);
  fit.chisqr = fmin/fit.ndf;

  // residuals at the fitted parameters
  // (BLC1 at VI, BLC2 propagated to VO)
  const Double_t x = fit.par[0], u = fit.par[1];
  const Double_t y = fit.par[2], v = fit.par[3];
  fit.res1.clear();
  fit.res2.clear();
  for(const auto& h : g_blc1_hits){
    Double_t dz   = h.z - kZVI;
    Double_t scal = (x+u*dz)*TMath::Cos(h.tilt)
                  + (y+v*dz)*TMath::Sin(h.tilt);
    fit.res1.push_back(h.s - scal);
  }
  Double_t p2[kNParam] = {0., 0., 0., 0., 0.};
  gTM.CalcBLC1toBLC2(fit.par, p2, kMatrixOrder);
  for(Int_t i=0; i<4; ++i) fit.vo[i] = p2[i];
  for(const auto& h : g_blc2_hits){
    Double_t dz2  = h.z - kZVO;
    Double_t scal = (fit.vo[0]+fit.vo[1]*dz2)*TMath::Cos(h.tilt)
                  + (fit.vo[2]+fit.vo[3]*dz2)*TMath::Sin(h.tilt);
    fit.res2.push_back(h.s - scal);
  }
  return true;
}


}

//_____________________________________________________________________________
// Central momentum from the run-by-run D5 field table (conf key "D5"), looked
// up from the event-header run number whenever it changes. Without the table,
// or for a run not in it, the TM file value is kept.
// The beam charge for the HS RK propagation follows the D5 field sign
// (-1 without the table, for a run not in it, or with D5 off).
static Int_t gBeamCharge = -1;
static constexpr Double_t MinD5Field = 0.01; // [T], below this D5 is off

void
UpdateCentralMomentum(UInt_t run)
{
  static Bool_t   s_first = true;
  static UInt_t   s_run   = 0;
  static Double_t s_tm_p0 = 0.;
  if(!gD5.IsReady()) return;
  if(s_first){
    s_tm_p0 = gTM.GetCentralMomentum();
    s_first = false;
  }
  else if(run == s_run){
    return;
  }
  s_run = run;
  Double_t field, rms;
  if(!gD5.GetField(run, field, rms)){
    gTM.SetCentralMomentum(s_tm_p0);
    gBeamCharge = -1;
    std::cerr << "#W UserK18Tracking run " << run << " not in the D5 table,"
              << " keep TM central momentum " << s_tm_p0 << " GeV/c" << std::endl;
    return;
  }
  const Double_t p0 = D5FieldMan::CentralMomentum(field);
  gTM.SetCentralMomentum(p0);
  gBeamCharge = (std::abs(field) < MinD5Field) ? -1 : (field > 0. ? 1 : -1);
  std::cout << "#D UserK18Tracking run " << run << " : D5 = " << field
            << " T -> central momentum " << p0 << " GeV/c, charge "
            << gBeamCharge << std::endl;
  if(std::abs(field) < MinD5Field)
    std::cerr << "#W UserK18Tracking run " << run << " : D5 off,"
              << " beam charge set to -1" << std::endl;
  if(rms > D5FieldMan::kMaxRms)
    std::cerr << "#W UserK18Tracking run " << run << " : D5 rms " << rms
              << " T, D5 changed during the run" << std::endl;
}

//_____________________________________________________________________________
Bool_t
ProcessBegin()
{
  event.run_number = gUnpacker.get_run_number();
  UpdateCentralMomentum(event.run_number);
  event.event_number = gUnpacker.get_event_number();
  event.beam_flag = beam::kUnknown;
  event.trig_flag.clear();
  event.trig_pat.clear();

  event.bhtRawSeg.clear();
  event.bhtRawTdcU.clear();
  event.bhtRawTdcD.clear();
  event.bacRawSeg.clear();
  event.bacRawTdc.clear();
  event.bacRawAdc.clear();
  event.nhBht     = 0;
  event.nhBhtGood = 0;
  event.bhtSeg.clear();
  event.bhtCTime.clear();
  event.nhBh2     = 0;
  event.nhBh2Good = 0;
  event.bh2Seg.clear();
  event.bh2MeanTime.clear();
  event.bh2CTime0.clear();
  event.bh2DeltaE.clear();
  event.time0    = TMath::QuietNaN();
  event.time0Seg = TMath::QuietNaN();
  event.btof0    = TMath::QuietNaN();
  event.btof0Seg = TMath::QuietNaN();
  event.btofAll.clear();
  event.btofBhtSeg.clear();
  event.btofBh2Seg.clear();
  event.btofBh2MeanTime.clear();

  event.ntBcIn  = 0;
  event.ntBcOut = 0;
  event.ntK18   = 0;
  event.chisqrBcIn.clear();
  event.chisqrBcOut.clear();
  event.resBcIn.clear();
  event.resBcOut.clear();
  event.chisqrK18.clear();
  event.ndfK18.clear();
  event.resK18BcIn.clear();
  event.resK18BcOut.clear();
  event.delta.clear();
  event.pk18.clear();
  event.px.clear();
  event.py.clear();
  event.pz.clear();
  event.xin.clear();
  event.yin.clear();
  event.uin.clear();
  event.vin.clear();
  event.xout.clear();
  event.yout.clear();
  event.uout.clear();
  event.vout.clear();
  event.x0BcOut.clear();
  event.y0BcOut.clear();
  event.u0BcOut.clear();
  event.v0BcOut.clear();
  for(auto* v : {&event.x0BcIn, &event.y0BcIn, &event.u0BcIn, &event.v0BcIn,
                 &event.xpredVO, &event.ypredVO, &event.upredVO, &event.vpredVO,
                 &event.zc1a, &event.x1a, &event.u1a, &event.y1a, &event.v1a, &event.px1a, &event.py1a, &event.nh1a,
                 &event.zc1b, &event.x1b, &event.u1b, &event.y1b, &event.v1b, &event.px1b, &event.py1b, &event.nh1b}) v->clear();
  for(auto* v : {&event.plBcIn, &event.rsBcIn, &event.dlBcIn, &event.txBcIn, &event.tyBcIn,
                 &event.plBcOut, &event.rsBcOut, &event.dlBcOut, &event.txBcOut, &event.tyBcOut,
                 &event.dtBcIn, &event.wiBcIn, &event.wpBcIn, &event.shBcIn, &event.hzBcIn,
                 &event.dtBcOut, &event.wiBcOut, &event.wpBcOut, &event.shBcOut, &event.hzBcOut}) v->clear();
  event.rkStatusBeam.clear();
  event.xBh2.clear();
  event.yBh2.clear();
  event.bh2SegCalc.clear();
  event.bh2MatchSeg.clear();
  event.dxBh2.clear();
  event.bh2Match.clear();
  event.kbeamK      = -1;
  event.kbeamBtof   = TMath::QuietNaN();
  event.kbeamKSeg.clear();
  event.kbeamTrack  = -1;
  event.kbeamDx     = TMath::QuietNaN();
  event.kbeamNTrack = 0;
  event.kbeamInBac  = 0;
  event.kbeamBacHit = 0;
  event.kbeamSel    = -1;
  event.xBac.clear();
  event.yBac.clear();
  event.inBac.clear();
  event.rkStatusHS.clear();
  event.xvpHS.clear();
  event.yvpHS.clear();
  event.zvpHS.clear();
  event.uvpHS.clear();
  event.vvpHS.clear();
  event.pvpHS.clear();
  event.pxvpHS.clear();
  event.pyvpHS.clear();
  event.pzvpHS.clear();

  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessNormal()
{
  using root::HF1;

  RawData rawData;
  for (const auto& name : DCNameList.at("BcIn"))  rawData.DecodeHits(name);
  for (const auto& name : DCNameList.at("BcOut")) rawData.DecodeHits(name);

  EventAnalyzer evAna;

  HF1("Status", 0);
  rawData.DecodeHits("TriggerFlag");
  evAna.TriggerFlag(rawData);
  for(const auto& hit: rawData.GetHodoRawHC("TriggerFlag")){
    event.trig_flag.push_back(hit->GetArrayTdc());
    event.trig_pat.push_back(hit->SegmentId());
  }

  HF1("Status", 1);
  rawData.DecodeHits("BAC"); // for beam_flag
  rawData.DecodeHits("BHT"); // for beam_flag and BTOF
  rawData.DecodeHits("BH2");
  event.beam_flag = evAna.BeamFlag(rawData);
  for(const auto& hit: rawData.GetHodoRawHC("BHT")){
    event.bhtRawSeg.push_back(hit->SegmentId());
    event.bhtRawTdcU.push_back(hit->GetArrayTdcUp());
    event.bhtRawTdcD.push_back(hit->GetArrayTdcDown());
  }
  for(const auto& hit: rawData.GetHodoRawHC("BAC")){
    event.bacRawSeg.push_back(hit->SegmentId());
    event.bacRawTdc.push_back(hit->GetArrayTdcLeading());
    event.bacRawAdc.push_back(hit->GetAdc());
  }

  // BHT/BH2 calibrated hits for the beam count: timing, multiplicity,
  // and the BH2 segments matched to K18 tracks below
  HodoAnalyzer hodoAna(rawData);
  hodoAna.DecodeHits<FiberHit>("BHT");
  hodoAna.DecodeHits<BH2Hit>("BH2");
  for(Int_t i=0, n=hodoAna.GetNHits("BHT"); i<n; ++i){
    const auto& hit = hodoAna.GetHit("BHT", i);
    if(!hit) continue;
    std::vector<Double_t> ct;
    Bool_t good = false;
    for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
      const Double_t t = hit->CMeanTime(j);
      ct.push_back(t);
      if(gUser.IsInRange("BHT_Time", t)) good = true;
    }
    if(ct.empty()) continue;
    event.bhtSeg.push_back(hit->SegmentId());
    event.bhtCTime.push_back(ct);
    ++event.nhBht;
    if(good) ++event.nhBhtGood;
  }
  // good BH2 hits for the track matching: {segment, MeanTime}
  std::vector<std::pair<Int_t, Double_t>> bh2Good;
  for(Int_t i=0, n=hodoAna.GetNHits("BH2"); i<n; ++i){
    const auto& hit = hodoAna.GetHit<BH2Hit>("BH2", i);
    if(!hit) continue;
    std::vector<Double_t> mt, ct0, de;
    Double_t best = TMath::QuietNaN();
    for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
      const Double_t t = hit->MeanTime(j);
      mt.push_back(t);
      ct0.push_back(hit->CTime0(j));
      de.push_back(hit->DeltaE(j));
      if(gUser.IsInRange("T0_Time", t)
         && !(TMath::Abs(best) <= TMath::Abs(t)))
        best = t;
    }
    if(mt.empty()) continue;
    const Int_t seg = hit->SegmentId();
    event.bh2Seg.push_back(seg);
    event.bh2MeanTime.push_back(mt);
    event.bh2CTime0.push_back(ct0);
    event.bh2DeltaE.push_back(de);
    ++event.nhBh2;
    if(!TMath::IsNaN(best)){
      ++event.nhBh2Good;
      bh2Good.emplace_back(seg, best);
      HF1("BH2_GoodHitPat", seg);
    }
  }
  event.time0    = hodoAna.Time0();
  event.time0Seg = hodoAna.Time0Seg();
  event.btof0    = hodoAna.Btof0();
  event.btof0Seg = hodoAna.Btof0Seg();
  HF1("BHT_Multi", event.nhBhtGood);
  HF1("BH2_Multi", event.nhBh2Good);
  if(!TMath::IsNaN(event.btof0)) HF1("Btof0", event.btof0);
  for(std::size_t ib=0; ib<event.bh2Seg.size(); ++ib){
    for(std::size_t jb=0; jb<event.bh2CTime0[ib].size(); ++jb){
      const Double_t ct0 = event.bh2CTime0[ib][jb];
      const Double_t mt  = event.bh2MeanTime[ib][jb];
      for(std::size_t it=0; it<event.bhtSeg.size(); ++it){
        for(const auto& cmt : event.bhtCTime[it]){
          event.btofAll.push_back(cmt - ct0);
          event.btofBhtSeg.push_back(event.bhtSeg[it]);
          event.btofBh2Seg.push_back(event.bh2Seg[ib]);
          event.btofBh2MeanTime.push_back(mt);
          if(gUser.IsInRange("T0_Time", mt)) HF1("Btof_All", cmt - ct0);
        }
      }
    }
  }

  HF1("Status", 2);
  DCAnalyzer dcAna(rawData);

  // BcIn (BLC1)
  dcAna.DecodeBcInHits();
  dcAna.TotCut("BLC1a");
  dcAna.TotCut("BLC1b");
  dcAna.DriftTimeCut("BLC1a");
  dcAna.DriftTimeCut("BLC1b");
  dcAna.TrackSearchBcIn();

  // BcOut (BLC2)
  dcAna.DecodeBcOutHits();
  dcAna.TotCut("BLC2a");
  dcAna.TotCut("BLC2b");
  dcAna.DriftTimeCut("BLC2a");
  dcAna.DriftTimeCut("BLC2b");
  dcAna.TrackSearchBcOut();

  const auto& contIn  = dcAna.GetBcInTrackContainer();
  const auto& contOut = dcAna.GetBcOutTrackContainer();
  event.ntBcIn  = contIn.size();
  event.ntBcOut = contOut.size();
  if(contIn.empty() || contOut.empty()) return true;
  if(!gTM.IsReady())                    return true;

  HF1("Status", 3);

  // combinatorial fit of all BcIn-BcOut pairs
  const Int_t nIn  = TMath::Min((Int_t)contIn.size(),  kMaxNTrack);
  const Int_t nOut = TMath::Min((Int_t)contOut.size(), kMaxNTrack);
  std::vector<K18Fit> cands;
  for(Int_t i=0; i<nIn; ++i){
    for(Int_t j=0; j<nOut; ++j){
      K18Fit fit;
      fit.ibcin  = i;
      fit.ibcout = j;
      if(DoK18Fit(contIn[i], contOut[j], fit))
        cands.push_back(std::move(fit));
    }
  }
  std::sort(cands.begin(), cands.end(),
            [](const K18Fit& a, const K18Fit& b){
              return a.chisqr < b.chisqr;
            });

  // greedy exclusive pairing: a local track joins only one K18 track
  std::vector<Bool_t> used1(nIn, false), used2(nOut, false);
  const Double_t p0 = gTM.GetCentralMomentum();
  // BH2/BAC centers from DCGEO (global frame; their local length L is 0)
  const ThreeVector posBH2 = gGeom.GetGlobalPosition("BH2");
  const ThreeVector posBAC = gGeom.GetGlobalPosition("BAC");
  // RK planes, ascending in z
  const Bool_t bh2First = posBH2.z() < posBAC.z();
  const std::vector<Double_t> zBeamPlanes = bh2First
    ? std::vector<Double_t>{posBH2.z(), posBAC.z()}
    : std::vector<Double_t>{posBAC.z(), posBH2.z()};
  for(const auto& fit : cands){
    if(used1[fit.ibcin] || used2[fit.ibcout]) continue;
    used1[fit.ibcin]  = true;
    used2[fit.ibcout] = true;

    const DCLocalTrack* blc1 = contIn[fit.ibcin];
    const DCLocalTrack* blc2 = contOut[fit.ibcout];

    event.chisqrBcIn.push_back(blc1->GetChiSquare());
    event.chisqrBcOut.push_back(blc2->GetChiSquare());
    std::vector<Double_t> r1, r2;
    for(Int_t i=0, n=blc1->GetNHit(); i<n; ++i)
      r1.push_back(blc1->GetHit(i)->GetResidual());
    for(Int_t i=0, n=blc2->GetNHit(); i<n; ++i)
      r2.push_back(blc2->GetHit(i)->GetResidual());
    event.resBcIn.push_back(r1);
    event.resBcOut.push_back(r2);

    event.chisqrK18.push_back(fit.chisqr);
    event.ndfK18.push_back(fit.ndf);
    event.resK18BcIn.push_back(fit.res1);
    event.resK18BcOut.push_back(fit.res2);

    // Residual diagnostics: local-track residuals and residuals from the
    // combined K18 transfer-matrix fit, filled for each wire hit.
    for(Int_t ihit=0, n=blc1->GetNHit(); ihit<n; ++ihit){
      const auto* hit = blc1->GetHit(ihit);
      const Int_t plane = hit->GetHit()->PlaneId();
      root::HF1("K18_BcIn_LocalResidual", hit->GetResidual());
      root::HF2("K18_BcIn_LocalResidual_vs_Plane", plane, hit->GetResidual());
      root::HF1("K18_BcIn_FitResidual", fit.res1.at(ihit));
      root::HF2("K18_BcIn_FitResidual_vs_Plane", plane, fit.res1.at(ihit));
    }
    for(Int_t ihit=0, n=blc2->GetNHit(); ihit<n; ++ihit){
      const auto* hit = blc2->GetHit(ihit);
      const Int_t plane = hit->GetHit()->PlaneId();
      root::HF1("K18_BcOut_LocalResidual", hit->GetResidual());
      root::HF2("K18_BcOut_LocalResidual_vs_Plane", plane, hit->GetResidual());
      root::HF1("K18_BcOut_FitResidual", fit.res2.at(ihit));
      root::HF2("K18_BcOut_FitResidual_vs_Plane", plane, fit.res2.at(ihit));
    }

    event.xin.push_back(fit.par[0]);
    event.uin.push_back(fit.par[1]);
    event.yin.push_back(fit.par[2]);
    event.vin.push_back(fit.par[3]);
    event.delta.push_back(fit.par[4]);
    event.xout.push_back(fit.vo[0]);
    event.uout.push_back(fit.vo[1]);
    event.yout.push_back(fit.vo[2]);
    event.vout.push_back(fit.vo[3]);

    // measured BcOut local track at the VO plane, to be compared
    // with the fitted VO state for frame-consistency checks
    event.x0BcOut.push_back(blc2->GetX0() + blc2->GetU0()*kZVO);
    event.u0BcOut.push_back(blc2->GetU0());
    event.y0BcOut.push_back(blc2->GetY0() + blc2->GetV0()*kZVO);
    event.v0BcOut.push_back(blc2->GetV0());
    {
      Double_t pin[kNParam] = {blc1->GetX0() + blc1->GetU0()*kZVI, blc1->GetU0(),
                               blc1->GetY0() + blc1->GetV0()*kZVI, blc1->GetV0(), fit.par[4]};
      Double_t pvo[kNParam] = {0., 0., 0., 0., 0.};
      gTM.CalcBLC1toBLC2(pin, pvo, kMatrixOrder);
      event.x0BcIn.push_back(pin[0]); event.u0BcIn.push_back(pin[1]);
      event.y0BcIn.push_back(pin[2]); event.v0BcIn.push_back(pin[3]);
      event.xpredVO.push_back(pvo[0]); event.upredVO.push_back(pvo[1]);
      event.ypredVO.push_back(pvo[2]); event.vpredVO.push_back(pvo[3]);
    }
    {
      // per-hit dump
      auto dump = [](const DCLocalTrack* tr, std::vector<Double_t>& pl, std::vector<Double_t>& rs, std::vector<Double_t>& dl,
                     std::vector<Double_t>& tx, std::vector<Double_t>& ty){
        for(Int_t i=0, n=tr->GetNHit(); i<n; ++i){
          const auto* h = tr->GetHit(i); const Double_t z = h->GetZ();
          pl.push_back(h->GetHit()->PlaneId()); rs.push_back(h->GetResidual()); dl.push_back(h->GetDriftLength());
          tx.push_back(tr->GetX0() + tr->GetU0()*z); ty.push_back(tr->GetY0() + tr->GetV0()*z);
        }
      };
      std::vector<Double_t> a1, a2, a3, a4, a5, b1, b2, b3, b4, b5;
      dump(blc1, a1, a2, a3, a4, a5); dump(blc2, b1, b2, b3, b4, b5);
      auto dump2 = [](const DCLocalTrack* tr, tdc_t& dt, tdc_t& wi, tdc_t& wp, tdc_t& sh, tdc_t& hz){
        std::vector<Double_t> v1, v2, v3, v4, v5;
        for(Int_t i=0, n=tr->GetNHit(); i<n; ++i){
          const auto* h = tr->GetHit(i);
          v1.push_back(h->GetDriftTime()); v2.push_back(h->GetWire()); v3.push_back(h->GetWirePosition());
          v4.push_back(h->GetLocalHitPos()); v5.push_back(h->GetZ());
        }
        dt.push_back(v1); wi.push_back(v2); wp.push_back(v3); sh.push_back(v4); hz.push_back(v5);
      };
      dump2(blc1, event.dtBcIn, event.wiBcIn, event.wpBcIn, event.shBcIn, event.hzBcIn);
      dump2(blc2, event.dtBcOut, event.wiBcOut, event.wpBcOut, event.shBcOut, event.hzBcOut);
      event.plBcIn.push_back(a1); event.rsBcIn.push_back(a2); event.dlBcIn.push_back(a3); event.txBcIn.push_back(a4); event.tyBcIn.push_back(a5);
      event.plBcOut.push_back(b1); event.rsBcOut.push_back(b2); event.dlBcOut.push_back(b3); event.txBcOut.push_back(b4); event.tyBcOut.push_back(b5);
      // BLC1a / BLC1b separate fits; s = (x + u z) cos(t) + (y + v z) sin(t), z measured from the chamber centre
      for(Int_t ch=0; ch<2; ++ch){
        std::vector<Double_t> zz, ss, cc, sn;
        for(Int_t i=0, n=blc1->GetNHit(); i<n; ++i){
          const auto* h = blc1->GetHit(i); const Double_t z = h->GetZ();
          if((ch==0) != (z<0.)) continue;
          const Double_t t = h->GetTiltAngle()*TMath::DegToRad();
          zz.push_back(z); ss.push_back(h->GetLocalHitPos()); cc.push_back(std::cos(t)); sn.push_back(std::sin(t));
        }
        Double_t zc = 0.; for(auto z : zz) zc += z; zc = zz.empty() ? (ch==0 ? -150. : 150.) : zc/zz.size();
        const Double_t nan = TMath::QuietNaN();
        Double_t fx = nan, fu = nan, fy = nan, fv = nan, qx = nan, qy = nan;
        if(zz.size() >= 4){
          TMatrixDSym A(4); TVectorD b(4);
          for(size_t i=0; i<zz.size(); ++i){
            const Double_t dz = zz[i]-zc, g[4] = {cc[i], cc[i]*dz, sn[i], sn[i]*dz};
            for(Int_t j=0; j<4; ++j){ b[j] += g[j]*ss[i]; for(Int_t k=0; k<4; ++k) A(j,k) += g[j]*g[k]; }
          }
          Double_t det = 0.; A.Invert(&det);
          if(det != 0.){ TVectorD p = A*b; fx = p[0]; fu = p[1]; fy = p[2]; fv = p[3]; }
          TMatrixDSym B(2); TVectorD c(2);
          for(size_t i=0; i<zz.size(); ++i){
            const Double_t dz = zz[i]-zc, r = ss[i] - (blc1->GetU0()*cc[i] + blc1->GetV0()*sn[i])*dz, g[2] = {cc[i], sn[i]};
            for(Int_t j=0; j<2; ++j){ c[j] += g[j]*r; for(Int_t k=0; k<2; ++k) B(j,k) += g[j]*g[k]; }
          }
          Double_t det2 = 0.; B.Invert(&det2);
          if(det2 != 0.){ TVectorD q = B*c; qx = q[0]; qy = q[1]; }
        }
        // x0 + u0 z convention: positions are at z = zc
        (ch==0 ? event.zc1a : event.zc1b).push_back(zc);
        (ch==0 ? event.x1a : event.x1b).push_back(fx); (ch==0 ? event.u1a : event.u1b).push_back(fu);
        (ch==0 ? event.y1a : event.y1b).push_back(fy); (ch==0 ? event.v1a : event.v1b).push_back(fv);
        (ch==0 ? event.px1a : event.px1b).push_back(qx); (ch==0 ? event.py1a : event.py1b).push_back(qy);
        (ch==0 ? event.nh1a : event.nh1b).push_back(zz.size());
      }
    }

    // fitted VO state RK-propagated through the SHS field to BH2/BAC
    const Double_t pBeam = p0*(1. + fit.par[4]);
    std::vector<ThreeVector> beamPos;
    const Bool_t rkOk = PropagateToPlanes(fit.vo, pBeam, gBeamCharge,
                                          zBeamPlanes, beamPos);
    const ThreeVector& atBH2 = beamPos[bh2First ? 0 : 1];
    const ThreeVector& atBAC = beamPos[bh2First ? 1 : 0];
    event.rkStatusBeam.push_back(rkOk ? 1 : 0);
    const Double_t xb = atBH2.x();
    const Double_t yb = atBH2.y();
    // position relative to the BH2 center, for the segment table
    const Double_t xbRel = xb - posBH2.x();
    const Double_t ybRel = yb - posBH2.y();
    Int_t    mseg = -1;
    Double_t mdx  = kNoMatchDx;
    for(const auto& g : (rkOk ? bh2Good : decltype(bh2Good){})){
      const Double_t dx = xbRel - BH2SegCenter[g.first];
      if(mseg < 0 || TMath::Abs(dx) < TMath::Abs(mdx)){
        mseg = g.first;
        mdx  = dx;
      }
    }
    const Int_t match = (mseg >= 0 && TMath::Abs(mdx) < kBh2XAcc
                         && TMath::Abs(ybRel) < kBh2YHalf) ? 1 : 0;
    event.xBh2.push_back(xb);
    event.yBh2.push_back(yb);
    event.bh2SegCalc.push_back(rkOk ? Bh2SegFromX(xbRel) : -2);
    event.bh2MatchSeg.push_back(mseg);
    event.dxBh2.push_back(mdx);
    event.bh2Match.push_back(match);
    const Double_t xa = atBAC.x();
    const Double_t ya = atBAC.y();
    event.xBac.push_back(xa);
    event.yBac.push_back(ya);
    event.inBac.push_back((rkOk
                           && TMath::Abs(xa - posBAC.x()) < kBacXSize/2.
                           && TMath::Abs(ya - posBAC.y()) < kBacYSize/2.)
                          ? 1 : 0);
    if(rkOk) root::HF2("K18_BH2_XY", xbRel, ybRel);
    if(mseg >= 0){
      root::HF1("K18_BH2_dX", mdx);
      root::HF2("K18_BH2_dX_vs_Seg", mseg, mdx);
    }
    if(rkOk){
      for(const auto& g : bh2Good)
        root::HF2("K18_BH2_SegCalc_vs_HitSeg", Bh2SegFromX(xbRel), g.first);
    }

    // momentum from the fitted delta, directed along the fitted
    // VO-plane (exit) direction
    const Double_t p  = p0*(1. + fit.par[4]);
    const Double_t u  = fit.vo[1];
    const Double_t v  = fit.vo[3];
    const Double_t pz = p/TMath::Sqrt(1. + u*u + v*v);
    event.pk18.push_back(p);
    event.px.push_back(pz*u);
    event.py.push_back(pz*v);
    event.pz.push_back(pz);
    root::HF1("K18_Momentum", p);
    root::HF1("K18_Delta", fit.par[4]);

    // the VO state (BcOut local or K18 fit) is in the DCGEO global (FF) frame at z = kZVO;
    // HSTrack/RK work in the HypTPC frame (VO at z = -1149.7 there)
    const Double_t hsx = kHSStartFromBcOut ? blc2->GetX0() + blc2->GetU0()*kZVO : fit.vo[0];
    const Double_t hsu = kHSStartFromBcOut ? blc2->GetU0() : fit.vo[1];
    const Double_t hsy = kHSStartFromBcOut ? blc2->GetY0() + blc2->GetV0()*kZVO : fit.vo[2];
    const Double_t hsv = kHSStartFromBcOut ? blc2->GetV0() : fit.vo[3];
    HSTrack hs = HSTrack::GlobalToHypTPC(hsx, hsy, hsu, hsv, kZVO, p);
    hs.SetCharge(gBeamCharge);
    hs.Propagate();
    event.rkStatusHS.push_back(hs.IsPassed() ? 1 : 0);
    // Preserve the standard HSTrack virtual planes for downstream K18/TPC
    // reconstruction.
    event.xvpHS.push_back(hs.VPX());
    event.yvpHS.push_back(hs.VPY());
    event.zvpHS.push_back(hs.VPZ());
    event.uvpHS.push_back(hs.VPU());
    event.vvpHS.push_back(hs.VPV());
    event.pvpHS.push_back(hs.VPP());
    std::vector<Double_t> pxvp, pyvp, pzvp;
    const auto& vp_momentum = hs.VPMomentum();
    pxvp.reserve(vp_momentum.size());
    pyvp.reserve(vp_momentum.size());
    pzvp.reserve(vp_momentum.size());
    for(const auto& mom : vp_momentum){
      pxvp.push_back(mom.X());
      pyvp.push_back(mom.Y());
      pzvp.push_back(mom.Z());
    }
    event.pxvpHS.push_back(std::move(pxvp));
    event.pyvpHS.push_back(std::move(pyvp));
    event.pzvpHS.push_back(std::move(pzvp));
  }
  event.ntK18 = event.chisqrK18.size();

  if(event.ntK18 > 0) HF1("Status", 4);
  if(event.ntK18 > 0 && event.bh2Match.front() == 1) HF1("Status", 5);

  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessEnd()
{
  // K-beam selection (see the kbeam* branch comments in Event)
  if(gUser.Has("KBEAM_BtofK")){
    const Double_t kc = 0.5*(gUser.GetParameter("KBEAM_BtofK", 0)
                             + gUser.GetParameter("KBEAM_BtofK", 1));
    std::set<Int_t> kSeg;
    for(std::size_t i=0; i<event.btofAll.size(); ++i){
      if(!gUser.IsInRange("T0_Time", event.btofBh2MeanTime[i])) continue;
      if(!gUser.IsInRange("KBEAM_BtofK", event.btofAll[i])) continue;
      kSeg.insert(event.btofBh2Seg[i]);
      if(TMath::IsNaN(event.kbeamBtof)
         || TMath::Abs(event.btofAll[i] - kc) < TMath::Abs(event.kbeamBtof - kc))
        event.kbeamBtof = event.btofAll[i];
    }
    event.kbeamK = kSeg.empty() ? 0 : 1;
    event.kbeamKSeg.assign(kSeg.begin(), kSeg.end());
    // xBh2 is global; the DCGEO BH2 is at x = 0, as for BH2SegCenter
    for(std::size_t it=0; it<event.rkStatusBeam.size(); ++it){
      if(event.rkStatusBeam[it] != 1
         || TMath::Abs(event.yBh2[it]) >= kBh2YHalf) continue;
      Double_t best = TMath::QuietNaN();
      for(const auto s : kSeg){
        if(s < 0 || s >= NumOfSegBH2) continue;
        const Double_t dx = event.xBh2[it] - BH2SegCenter[s];
        if(TMath::IsNaN(best) || TMath::Abs(dx) < TMath::Abs(best)) best = dx;
      }
      if(TMath::IsNaN(best)) continue;
      if(TMath::Abs(best) < kKbeamDx) ++event.kbeamNTrack;
      if(TMath::IsNaN(event.kbeamDx) || TMath::Abs(best) < TMath::Abs(event.kbeamDx)){
        event.kbeamDx    = best;
        event.kbeamTrack = TMath::Abs(best) < kKbeamDx ? Int_t(it) : -1;
      }
    }
    if(event.kbeamTrack >= 0)
      event.kbeamInBac = event.inBac[event.kbeamTrack];
    for(const auto& v : event.bacRawTdc)
      for(const auto t : v)
        if(gUser.IsInRange("BAC_TDC", t)) ++event.kbeamBacHit;
    event.kbeamSel = (event.kbeamK == 1 && event.kbeamTrack >= 0
                      && event.kbeamInBac == 1 && event.kbeamBacHit == 0) ? 1 : 0;
  }
  tree->Fill();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{
  hist::BuildStatus();
  hist::BuildTriggerFlag();

  // K18 wire residuals: local-track fit versus combined transfer-matrix fit.
  root::HB1("K18_BcIn_LocalResidual;BcIn local residual [mm];Counts",
            400, -5., 5.);
  root::HB1("K18_BcOut_LocalResidual;BcOut local residual [mm];Counts",
            400, -5., 5.);
  root::HB1("K18_BcIn_FitResidual;BcIn K18-fit residual [mm];Counts",
            400, -5., 5.);
  root::HB1("K18_BcOut_FitResidual;BcOut K18-fit residual [mm];Counts",
            400, -5., 5.);
  root::HB2("K18_BcIn_LocalResidual_vs_Plane;plane;residual [mm]",
            8, -0.5, 7.5, 400, -5., 5.);
  root::HB2("K18_BcOut_LocalResidual_vs_Plane;plane;residual [mm]",
            8, -0.5, 7.5, 400, -5., 5.);
  root::HB2("K18_BcIn_FitResidual_vs_Plane;plane;residual [mm]",
            8, -0.5, 7.5, 400, -5., 5.);
  root::HB2("K18_BcOut_FitResidual_vs_Plane;plane;residual [mm]",
            8, -0.5, 7.5, 400, -5., 5.);
  root::HB1("K18_Momentum;Momentum [GeV/c];Counts", 734, 0., 1.101); // 1.5 MeV/c bins
  root::HB1("K18_Delta;delta = (p-p0)/p0;Counts", 200, -0.2, 0.2);

  // beam hodoscopes and K18-BH2 matching
  root::HB1("BHT_Multi;BHT good-hit multiplicity;Counts", 64, -0.5, 63.5);
  root::HB1("BH2_Multi;BH2 good-hit multiplicity;Counts",
            NumOfSegBH2+1, -0.5, NumOfSegBH2+0.5);
  root::HB1("BH2_GoodHitPat;BH2 segment;Counts",
            NumOfSegBH2, -0.5, NumOfSegBH2-0.5);
  root::HB1("Btof0;BTOF (BHT - Time0) [ns];Counts", 400, -20., 20.);
  root::HB1("Btof_All;BTOF all BHT x BH2 (T0_Time) [ns];Counts", 1000, -50., 50.);
  root::HB2("K18_BH2_XY;x at BH2 [mm];y at BH2 [mm]",
            200, -200., 200., 200, -200., 200.);
  root::HB1("K18_BH2_dX;x_{track} - x_{seg} at BH2 [mm];Counts",
            400, -100., 100.);
  root::HB2("K18_BH2_dX_vs_Seg;BH2 hit segment;x_{track} - x_{seg} [mm]",
            NumOfSegBH2, -0.5, NumOfSegBH2-0.5, 400, -100., 100.);
  root::HB2("K18_BH2_SegCalc_vs_HitSeg;track segment;BH2 good-hit segment",
            NumOfSegBH2+10, -5.5, NumOfSegBH2+4.5,
            NumOfSegBH2, -0.5, NumOfSegBH2-0.5);

  tree = new TTree("k18", "Data Summary Table of K18Tracking");
  tree->Branch("run_number", &event.run_number);
  tree->Branch("event_number", &event.event_number);
  tree->Branch("beam_flag", &event.beam_flag, "beam_flag/I");
  tree->Branch("trig_flag", &event.trig_flag);
  tree->Branch("trig_pat", &event.trig_pat);

  // beam hodoscopes
  tree->Branch("bhtRawSeg", &event.bhtRawSeg);
  tree->Branch("bhtRawTdcU", &event.bhtRawTdcU);
  tree->Branch("bhtRawTdcD", &event.bhtRawTdcD);
  tree->Branch("bacRawSeg", &event.bacRawSeg);
  tree->Branch("bacRawTdc", &event.bacRawTdc);
  tree->Branch("bacRawAdc", &event.bacRawAdc);
  tree->Branch("nhBht", &event.nhBht);
  tree->Branch("nhBhtGood", &event.nhBhtGood);
  tree->Branch("bhtSeg", &event.bhtSeg);
  tree->Branch("bhtCTime", &event.bhtCTime);
  tree->Branch("nhBh2", &event.nhBh2);
  tree->Branch("nhBh2Good", &event.nhBh2Good);
  tree->Branch("bh2Seg", &event.bh2Seg);
  tree->Branch("bh2MeanTime", &event.bh2MeanTime);
  tree->Branch("bh2CTime0", &event.bh2CTime0);
  tree->Branch("bh2DeltaE", &event.bh2DeltaE);
  tree->Branch("time0", &event.time0);
  tree->Branch("time0Seg", &event.time0Seg);
  tree->Branch("btof0", &event.btof0);
  tree->Branch("btof0Seg", &event.btof0Seg);
  tree->Branch("btofAll", &event.btofAll);
  tree->Branch("btofBhtSeg", &event.btofBhtSeg);
  tree->Branch("btofBh2Seg", &event.btofBh2Seg);
  tree->Branch("btofBh2MeanTime", &event.btofBh2MeanTime);

  // BcIn/BcOut local tracking (per K18 track)
  tree->Branch("ntBcIn", &event.ntBcIn);
  tree->Branch("ntBcOut", &event.ntBcOut);
  tree->Branch("chisqrBcIn", &event.chisqrBcIn);
  tree->Branch("chisqrBcOut", &event.chisqrBcOut);
  tree->Branch("resBcIn", &event.resBcIn);
  tree->Branch("resBcOut", &event.resBcOut);
  tree->Branch("x0BcOut", &event.x0BcOut);
  tree->Branch("y0BcOut", &event.y0BcOut);
  tree->Branch("u0BcOut", &event.u0BcOut);
  tree->Branch("v0BcOut", &event.v0BcOut);
  tree->Branch("x0BcIn", &event.x0BcIn);
  tree->Branch("y0BcIn", &event.y0BcIn);
  tree->Branch("u0BcIn", &event.u0BcIn);
  tree->Branch("v0BcIn", &event.v0BcIn);
  tree->Branch("xpredVO", &event.xpredVO);
  tree->Branch("ypredVO", &event.ypredVO);
  tree->Branch("upredVO", &event.upredVO);
  tree->Branch("vpredVO", &event.vpredVO);
  tree->Branch("dtBcIn", &event.dtBcIn);
  tree->Branch("wiBcIn", &event.wiBcIn);
  tree->Branch("wpBcIn", &event.wpBcIn);
  tree->Branch("shBcIn", &event.shBcIn);
  tree->Branch("hzBcIn", &event.hzBcIn);
  tree->Branch("dtBcOut", &event.dtBcOut);
  tree->Branch("wiBcOut", &event.wiBcOut);
  tree->Branch("wpBcOut", &event.wpBcOut);
  tree->Branch("shBcOut", &event.shBcOut);
  tree->Branch("hzBcOut", &event.hzBcOut);
  tree->Branch("zc1a", &event.zc1a);
  tree->Branch("x1a", &event.x1a);
  tree->Branch("u1a", &event.u1a);
  tree->Branch("y1a", &event.y1a);
  tree->Branch("v1a", &event.v1a);
  tree->Branch("px1a", &event.px1a);
  tree->Branch("py1a", &event.py1a);
  tree->Branch("nh1a", &event.nh1a);
  tree->Branch("zc1b", &event.zc1b);
  tree->Branch("x1b", &event.x1b);
  tree->Branch("u1b", &event.u1b);
  tree->Branch("y1b", &event.y1b);
  tree->Branch("v1b", &event.v1b);
  tree->Branch("px1b", &event.px1b);
  tree->Branch("py1b", &event.py1b);
  tree->Branch("nh1b", &event.nh1b);
  tree->Branch("plBcIn", &event.plBcIn);
  tree->Branch("rsBcIn", &event.rsBcIn);
  tree->Branch("dlBcIn", &event.dlBcIn);
  tree->Branch("txBcIn", &event.txBcIn);
  tree->Branch("tyBcIn", &event.tyBcIn);
  tree->Branch("plBcOut", &event.plBcOut);
  tree->Branch("rsBcOut", &event.rsBcOut);
  tree->Branch("dlBcOut", &event.dlBcOut);
  tree->Branch("txBcOut", &event.txBcOut);
  tree->Branch("tyBcOut", &event.tyBcOut);

  // K18 momentum fit (sorted by chisqrK18, exclusive pairs)
  tree->Branch("ntK18", &event.ntK18);
  tree->Branch("chisqrK18", &event.chisqrK18);
  tree->Branch("ndfK18", &event.ndfK18);
  tree->Branch("resK18BcIn", &event.resK18BcIn);
  tree->Branch("resK18BcOut", &event.resK18BcOut);
  tree->Branch("delta", &event.delta);
  tree->Branch("pk18", &event.pk18);
  tree->Branch("px", &event.px);
  tree->Branch("py", &event.py);
  tree->Branch("pz", &event.pz);
  tree->Branch("xin", &event.xin);
  tree->Branch("yin", &event.yin);
  tree->Branch("uin", &event.uin);
  tree->Branch("vin", &event.vin);
  tree->Branch("xout", &event.xout);
  tree->Branch("yout", &event.yout);
  tree->Branch("uout", &event.uout);
  tree->Branch("vout", &event.vout);
  tree->Branch("rkStatusBeam", &event.rkStatusBeam);
  tree->Branch("xBh2", &event.xBh2);
  tree->Branch("yBh2", &event.yBh2);
  tree->Branch("bh2SegCalc", &event.bh2SegCalc);
  tree->Branch("bh2MatchSeg", &event.bh2MatchSeg);
  tree->Branch("dxBh2", &event.dxBh2);
  tree->Branch("bh2Match", &event.bh2Match);
  tree->Branch("kbeamK", &event.kbeamK, "kbeamK/I");
  tree->Branch("kbeamBtof", &event.kbeamBtof, "kbeamBtof/D");
  tree->Branch("kbeamKSeg", &event.kbeamKSeg);
  tree->Branch("kbeamTrack", &event.kbeamTrack, "kbeamTrack/I");
  tree->Branch("kbeamDx", &event.kbeamDx, "kbeamDx/D");
  tree->Branch("kbeamNTrack", &event.kbeamNTrack, "kbeamNTrack/I");
  tree->Branch("kbeamInBac", &event.kbeamInBac, "kbeamInBac/I");
  tree->Branch("kbeamBacHit", &event.kbeamBacHit, "kbeamBacHit/I");
  tree->Branch("kbeamSel", &event.kbeamSel, "kbeamSel/I");
  tree->Branch("xBac", &event.xBac);
  tree->Branch("yBac", &event.yBac);
  tree->Branch("inBac", &event.inBac);
  tree->Branch("rk_statusHS", &event.rkStatusHS);
  tree->Branch("xvpHS", &event.xvpHS);
  tree->Branch("yvpHS", &event.yvpHS);
  tree->Branch("zvpHS", &event.zvpHS);
  tree->Branch("uvpHS", &event.uvpHS);
  tree->Branch("vvpHS", &event.vvpHS);
  tree->Branch("pvpHS", &event.pvpHS);
  tree->Branch("pxvpHS", &event.pxvpHS);
  tree->Branch("pyvpHS", &event.pyvpHS);
  tree->Branch("pzvpHS", &event.pzvpHS);

  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    (InitializeParameter<HodoParamMan>("HDPRM")) &&
    (InitializeParameter<HodoPHCMan>("HDPHC")) &&
    (InitializeParameter<DCTdcCalibMan>("DCTDC")) &&
    (InitializeParameter<DCDriftParamMan>("DCDRFT")) &&
    (InitializeParameter<DCGeomMan>("DCGEO")) &&
    (InitializeParameter<FieldMan>("FLDMAP")) &&
    (InitializeParameter<TransferMatrixMan>("TM")) &&
    (!HasKey("D5") || InitializeParameter<D5FieldMan>("D5")) &&
    (InitializeParameter<UserParamMan>("USER"));
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
