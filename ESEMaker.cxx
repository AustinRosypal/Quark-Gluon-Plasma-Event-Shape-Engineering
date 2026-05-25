/****************************************
 * Track-Tower fitting Jet finding code *
 * Author: Tong Liu			*
 * Framework from Xin Dong		*
 * Includes code from Joel Mazer        *
 ****************************************/
// using namespace fastjet;

#include "ESEMaker.h"
#ifndef ESEMaker_h
#include "StRoot/StPicoDstMaker/StPicoDst.h"
#include "StRoot/StPicoEvent/StPicoTrack.h"
#include "StRoot/StPicoEvent/StPicoEvent.h"
//#include "StRoot/StPicoEvent/StPicoV0.h"
#include "StRoot/StPicoDstMaker/StPicoDstMaker.h"
#endif
//#include "StPicoConstants.h"
//#include "StRoot/bbcsat/bbcsat.h"i
#include "Math/Math.h"
#include "Math/SpecFuncMathCore.h"
#include "Math/PdfFuncMathCore.h"
#include <limits>
#include "StThreeVectorF.hh"
#include "TH1F.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TH1I.h"
#include "TMath.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TFile.h"
#include "TRandom3.h"
#include "TF2.h"

#include <fastjet/Selector.hh>
#include <fastjet/AreaDefinition.hh>
#include <fastjet/tools/Subtractor.hh>
#include <fastjet/PseudoJet.hh>
#include <fastjet/ClusterSequence.hh>
#include "fastjet/ClusterSequenceArea.hh"
#include <fastjet/GhostedAreaSpec.hh>
#include <fastjet/JetDefinition.hh>
#include "fastjet/tools/JetMedianBackgroundEstimator.hh"
#include <fastjet/tools/BackgroundEstimatorBase.hh>

#include <iostream>

#define zmin -30
#define zmax 20

using namespace std;

ClassImp(ESEMaker)

Double_t func(Double_t *val, Double_t *par)
{
  // Float_t x = val[0];
  //Float_t y = val[1];
  Double_t f = 1;//x*x-y*y;
  return f;
}

double ESEMaker::FindAperp(int cent16) {
  std::vector<double> Aperps = {7.95,10.6,13.9,17.9,22.3,27.4,33,39.1,45.8,53.2,61.4,70.6,80.8,92.5,106,123};//from https://arxiv.org/pdf/1710.07098.pdf Table XX on pg. 23. Can replace with my own numbers if I do the Glauber calculation myself.
  //As a systematic could vary the Aperps by their quoted RMS from the paper.
  if (cent16 < 0) { return -1; } 
  return Aperps[cent16];
}

int ESEMaker::FindCent80(int Multiplicity) {
  int CentId = -1;

  //official run 19 200 GeV AuAu numbers from StRefMultCorr with linear interpolation between.
  //  std::vector<double> refmultcorrs = {850,797.6,745.2,692.8,640.4,588,567.6,547.2,526.8,506.4,486,469.6,453.2,436.8,420.4,404,390,376,362,348,334,322,310,298,286,274,263.8,253.6,243.4,233.2,223,214.4,205.8,197.2,188.6,180,172.8,165.6,158.4,151.2,144,137.8,131.6,125.4,119.2,113,108,103,98,93,88,83.6,79.2,74.8,70.4,66,62.6,59.2,55.8,52.4,49,46.4,43.8,41.2,38.6,36,33.8,31.6,29.4,27.2,25,23.6,22.2,20.8,19.4,18,16.8,15.6,14.4,13.2,12}; //linear interpolation between the 5% ranges to get 1% ranges
  //My run 19 200 GeV AuAu numbers from a first pass of the code, no linear interpolation, exact 1%
  std::vector<double> refmultcorrs = {1000,697,664,637,612,588,566,545,525,505,487,469,452,436,420,405,390,376,362,348,336,323,311,299,287,276,265,255,245,235,226,216,207,199,190,182,174,167,159,152,146,139,133,127,121,115,110,104,99,94,90,85,81,76,72,68,65,61,58,55,52,48,46,43,40,38,36,33,31,29,27,26,24,22,21,19,18,17,16,15,13};
  if(Multiplicity < refmultcorrs[refmultcorrs.size()-1]) {CentId = -1; return CentId;}        
  for (int i = 0; i < refmultcorrs.size(); ++ i) {
    if(Multiplicity > refmultcorrs[refmultcorrs.size()-i-1] && Multiplicity <= refmultcorrs[refmultcorrs.size()-i-2]) {
      CentId = i;
      return CentId;
    }
  }
  return CentId;//means it was > highest refmult, which shouldn't happen
}


//-----------------------------------------------------------------------------
ESEMaker::ESEMaker(const char* name, StPicoDstMaker *picoMaker,/* const char* prof,*/ const char* outName)
  : StMaker(name),
  fMinJetTrackPt(0.2),
  fMaxJetTrackPt(30.0),
  doUsePrimTracks(true),//different with joel's setting
  doUseTofMatch(false),
  fJetTrackEtaMin(-1.0),
  fJetTrackEtaMax(1.0),
  fJetTrackPhiMin(0.0),
  fJetTrackPhiMax(2.0*TMath::Pi()),
  fJetTrackDCAcut(1.0),//tong uses 3 because apparently people do for the RAA//3.0),
  fJetTracknHitsFit(15),
  fJetTracknHitsRatio(0.52),
  Bfield(0.0)
//  mVertex(0x0),
{
  mPicoDstMaker = picoMaker;
  mPicoDst = 0;
  
  mEpdHits = 0;

//  mProfile = prof;
  mOutName = outName;
}

//----------------------------------------------------------------------------- 
ESEMaker::~ESEMaker()
{ /*  */ }

//----------------------------------------------------------------------------- 
Int_t ESEMaker::Init() {
  //refmultCorr = new StRefMultCorr("grefmult","Run14_AuAu200_VpdMBnoVtx_LowMid","P16id");//for mid-lumi running//"Run14_AuAu200_VpdMB30");//not sure why it has to be grefmult to work...
  //refmultCorr = new StRefMultCorr("grefmult_P18ih_VpdMB30_AllLumi");
  refmultCorr = new StRefMultCorr("refmult");

  //EPD initialization
  mEpdHits = (TClonesArray*) StPicoDst::picoArray (StPicoArrays::EpdHit);
  
  mEpFinder = new StEpdEpFinder(16,"StEpdEpFinderCorrectionHistograms_OUTPUT.root","StEpdEpFinderCorrectionHistograms_INPUT.root");
  mEpFinder->SetnMipThreshold(0.3);    // recommended by EPD group
  mEpFinder->SetMaxTileWeight(3.0);     // recommended ~1 for low multiplicity (e.g. BES) to 3 for high multiplicity (e.g. 200 GeV)
  mEpFinder->SetEpdHitFormat(2);         // 2=pico


  DeclareHistograms();
  
  TRandom3 r;//temp

////  cout<<"Warning: Bad Tower Not Selected! Search for RunIsTowerOK to fix it."<<endl;
  return kStOK;
}

//----------------------------------------------------------------------------- 
Int_t ESEMaker::Finish() {
  mEpFinder->Finish();

  if(mOutName!="") {
    TFile *fout = new TFile(mOutName.Data(),"RECREATE");
    fout->cd();
    WriteHistograms();
    fout->Close();
  }
  return kStOK; 
}


void ESEMaker::DeclareHistograms() {
  TH1::SetDefaultSumw2(true);
  TH2::SetDefaultSumw2(true);
  TH3::SetDefaultSumw2(true);

  const int nptbins = 42;
  const Double_t ptbins[nptbins+1]={0,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2.,2.1,2.2,2.3,2.4,2.6,2.8,3,3.4,3.8,4.4,5,6,7,8,9,10,12,14,16,18,20,25,30};
  const int nEPbins = 8;
  const Double_t EPbins[nEPbins+1]={0,2*TMath::Pi()/8.0,2*2*TMath::Pi()/8.0,3*2*TMath::Pi()/8.0,4*2*TMath::Pi()/8.0,5*2*TMath::Pi()/8.0,6*2*TMath::Pi()/8.0,7*2*TMath::Pi()/8.0,8*2*TMath::Pi()/8.0};
  const int nq2bins = 200;
  const Double_t q2bins[nq2bins+1]={0,0.05,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0,1.05,1.1,1.15,1.2,1.25,1.3,1.35,1.4,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9,1.95,2.0,2.05,2.1,2.15,2.2,2.25,2.3,2.35,2.4,2.45,2.5,2.55,2.6,2.65,2.7,2.75,2.8,2.85,2.9,2.95,3.0,3.05,3.1,3.15,3.2,3.25,3.3,3.35,3.4,3.45,3.5,3.55,3.6,3.65,3.7,3.75,3.8,3.85,3.9,3.95,4.0,4.05,4.1,4.15,4.2,4.25,4.3,4.35,4.4,4.45,4.5,4.55,4.6,4.65,4.7,4.75,4.8,4.85,4.9,4.95,5.0,5.05,5.1,5.15,5.2,5.25,5.3,5.35,5.4,5.45,5.5,5.55,5.6,5.65,5.7,5.75,5.8,5.85,5.9,5.95,6.0,6.05,6.1,6.15,6.2,6.25,6.3,6.35,6.4,6.45,6.5,6.55,6.6,6.65,6.7,6.75,6.8,6.85,6.9,6.95,7.0,7.05,7.1,7.15,7.2,7.25,7.3,7.35,7.4,7.45,7.5,7.55,7.6,7.65,7.7,7.75,7.8,7.85,7.9,7.95,8.0,8.05,8.1,8.15,8.2,8.25,8.3,8.35,8.4,8.45,8.5,8.55,8.6,8.65,8.7,8.75,8.8,8.85,8.9,8.95,9.0,9.05,9.1,9.15,9.2,9.25,9.3,9.35,9.4,9.45,9.5,9.55,9.6,9.65,9.7,9.75,9.8,9.85,9.9,9.95,10.0};

  for(int i = 0; i <= 81; i ++) {
    Pt_Q2_fine[i] = new TH2D(Form("pt_Q2_fine_%i",i),";pt;q2",nptbins,ptbins,nq2bins,q2bins);
    Pt_EPphi_Q2_fine[i] = new TH3D(Form("pt_EPphi_Q2_fine_%i",i),";pt;EPphi;q2",nptbins,ptbins,nEPbins,EPbins,nq2bins,q2bins);
    refmult_Q2_fine[i] = new TH2D(Form("refmult_Q2_fine_%i",i),";ref mult;q2",1000,0,1000,200,0,10);    
    refmult_Q2_fine_syst[i] = new TH2D(Form("refmult_Q2_fine_syst_%i",i),";ref mult;q2",1000,0,1000,200,0,10);    
    Pt_Q2_fine_syst[i] = new TH2D(Form("pt_Q2_fine_syst_%i",i),";pt;q2",nptbins,ptbins,nq2bins,q2bins);
    Pt_EPphi_Q2_fine_syst[i] = new TH3D(Form("pt_EPphi_Q2_fine_syst_%i",i),";pt;EPphi;q2",nptbins,ptbins,nEPbins,EPbins,nq2bins,q2bins);
  }
  
  for(int i=0;i<=17;i++){

    Pt_Q2[i] = new TH2D(Form("pt_Q2_%i",i),";pt;q2",nptbins,ptbins,nq2bins,q2bins);
    Pt_EPphi_Q2[i] = new TH3D(Form("pt_EPphi_Q2_%i",i),";pt;EPphi;q2",nptbins,ptbins,nEPbins,EPbins,nq2bins,q2bins);
    
    Pt_eta_phi_pos[i] = new TH3D(Form("pt_eta_phi_pos_%i",i),"1/(2pi*pt)dN/dpt",600,0,30,4,-1,1,96,0,2.*TMath::Pi());
    Pt_eta_phi_neg[i] = new TH3D(Form("pt_eta_phi_neg_%i",i),"1/(2pi*pt)dN/dpt",600,0,30,4,-1,1,96,0,2.*TMath::Pi());

    if(i==17){
      Pt_eta_phi_pos[i]->SetName("pt_eta_phi_pos_overflow");
      Pt_eta_phi_neg[i]->SetName("pt_eta_phi_neg_overflow");
    }
  }
  histVxy = new TH2D("histVxy","",100,-0.25,0.25,100,-0.5,0);

  histVz = new TH1D("histVz","",200,-40,40);
  histcut = new TH1I("histcut","0:accept 1:badrun 2:vr 3:triggerid 4:zvert 5:zvert-vzvpd",6,-0.5,5.5);
  hist_refmultcorr_weight = new TH2D("hist_refmultcorr_weight","",1000,0,1000,120,0,3);
  hist_refmultcorr_weight_1D = new TH1D(/*"hist_refmultcorr_weight_1D"*/"hRefMultCorr_Weighted","",1000,0,1000);
  hist_refmultcorr = new TH1D("hist_refmultcorr","",1000,0,1000);
  hist_refmult = new TH1D("hist_refmult","",1000,0,1000);
  hist_refmultcorr_ptpos = new TH2D("hist_refmultcorr_ptpos","",1000,0,1000,600,0,30);
  hist_refmultcorr_ptneg = new TH2D("hist_refmultcorr_ptneg","",1000,0,1000,600,0,30);
  hist_refmultcorr1plus2_pt = new TH2D("hist_refmultcorr1plus2_pt","",3000,-0.5,2999.5,1000,0,30);
  hist_for_sos = new TH2D("hist_for_sos",";log(N_{ch}/A_{#perp});log(<p_{T}>/GeV);counts",1500,0,1.5,1000,-1,1);
  hist_for_sos_nolog = new TH2D("hist_for_sos_nolog",";N_{ch}/A_{#perp};<p_{T}>/GeV;counts",1500,0,30,1000,0,10);
  hist_for_sos_ref = new TH2D("hist_for_sos_ref",";N_{ch};<p_{T}>/GeV;counts",1500,0,3000,1000,0,10);
  hist_for_sos_normalized = new TH2D("hist_for_sos_normalized",";N_{ch}/N_{ch}^{0};<p_{T}>/<p_{T}>^{0};counts",1500,0,4,800,0,16);
  hist_for_sos_noarea = new TH2D("hist_for_sos_noarea",";N_{ch};<p_{T}>/GeV;counts",1500,0,3000,1000,0,10);
  nev_bin = new TH1D("nev_bin","number of events per centrality bin",18,-2.5,15.5);
  hist_refmult_btofmatch = new TH2D("hist_refmult_btofmatch","btofmatch vs refmult;btofmatch;refmult",600,-0.5,599.5,600,-0.5,599.5);
  hist_refmult_refmultcorr = new TH2D("hist_refmult_refmultcorr","refmult vs refmultcorr;refmult;refmultcorr",600,-0.5,599.5,600,-0.5,599.5);

  //tests
  hist_refmultcorr_vz_lumi_weighted = new TH3D("refmultcorr_vz_lumi_weighted","",800,0,800,64,-32,32,60,0,120000);
  hist_refmult_vz_lumi_weighted = new TH3D("refmult_vz_lumi_weighted","",800,0,800,64,-32,32,60,0,120000);
  hist_refmultcorr_vz_lumi = new TH3D("refmultcorr_vz_lumi","",800,0,800,64,-32,32,60,0,120000);
  hist_refmult_vz_lumi = new TH3D("refmult_vz_lumi","",800,0,800,64,-32,32,60,0,120000);

  refmult_test1 = new TH2D("refmult_test1",";refmult; refmult_corr",800,0,800,800,0,800);
  refmult_test2 = new TH2D("refmult_test2",";refmult; refmult_corr",800,0,800,800,0,800);
  refmult_test3 = new TH2D("refmult_test3",";refmult; refmult_corr",800,0,800,800,0,800);
  refmult_test4 = new TH2D("refmult_test4",";refmult; refmult_corr",800,0,800,800,0,800);
  refmult_test5 = new TH2D("refmult_test5",";refmult; refmult_corr",800,0,800,800,0,800);

  Q2_east_west_cent = new TH3D("Q2_east_west_cent","",16,0,16,200,0,10,200,0,10);

  rawQ2west_centX = new TH2D("rawQ2west_centX","",16,0,16,200,0,10);
  rawQ2west_centY = new TH2D("rawQ2west_centY","",16,0,16,200,0,10);
  rawQ2east_centX = new TH2D("rawQ2east_centX","",16,0,16,200,0,10);
  rawQ2east_centY = new TH2D("rawQ2east_centY","",16,0,16,200,0,10);
  rawQ2west_cent = new TH2D("rawQ2west_cent","",16,0,16,200,0,10);
  rawQ2east_cent = new TH2D("rawQ2east_cent","",16,0,16,200,0,10);
  weightQ2west_centX = new TH2D("weightQ2west_centX","",16,0,16,200,0,10);
  weightQ2west_centY = new TH2D("weightQ2west_centY","",16,0,16,200,0,10);
  weightQ2east_centX = new TH2D("weightQ2east_centX","",16,0,16,200,0,10);
  weightQ2east_centY = new TH2D("weightQ2east_centY","",16,0,16,200,0,10);
  weightQ2west_cent = new TH2D("weightQ2west_cent","",16,0,16,200,0,10);
  weightQ2east_cent = new TH2D("weightQ2east_cent","",16,0,16,200,0,10);
  
  prithwish_test = new TH3D("prithwish_test",";centrality;atan2(Q^{E}_{2,y}/Q^{E}_{2,x});atan2(Q^{W}_{2,y}/Q^{W}_{2,x})",16,0,16,50,-TMath::Pi(),TMath::Pi(),50,-TMath::Pi(),TMath::Pi());
  
  f = new TF2("f",func,-30,30,-30,30);//for use in rand_test later 
  rand_test = new TH2D("rand_test","",60,-30,30,60,-30,30);
  rand_atans_test = new TH2D("rand_atans_test","",50,-TMath::Pi(),TMath::Pi(),50,-TMath::Pi(),TMath::Pi());

  tristan_test_X = new TH3D("tristan_test_X",";centrality;Q^{E}_{2,x};Q^{W}_{2,x}",16,0,16,60,-200,200,60,-200,200);
  tristan_test_Y = new TH3D("tristan_test_Y",";centrality;Q^{E}_{2,y};Q^{W}_{2,y}",16,0,16,60,-200,200,60,-200,200);
  tristan_test_raw_X = new TH3D("tristan_test_raw_X",";centrality;Q^{E}_{2,x};Q^{W}_{2,x}",16,0,16,60,-200,200,60,-200,200);
  tristan_test_raw_Y = new TH3D("tristan_test_raw_Y",";centrality;Q^{E}_{2,x,raw};Q^{W}_{2,x,raw}",16,0,16,60,-200,200,60,-200,200);

  helen_test = new TH3D("helen_test",";centrality;Q^{E}_{2,y}/Q^{E}_{2,x};Q^{W}_{2,y}/Q^{W}_{2,x}",16,0,16,120,-30,30,120,-30,30);
  mult_east_west = new TH3D("mult_east_west",";centrality;mult. E; mult. W",16,0,16,100,0,1000,100,0,1000);
  mult_east_west_raw = new TH3D("mult_east_west_raw",";centrality;raw mult. E; raw mult. W",16,0,16,100,0,1000,100,0,1000);

  tpc_east_west = new TH3D("tpc_east_west",";centrality;q^{TPC-E}_{2};q^{TPC-W}_{2}",16,0,16,100,0,10,100,0,10);
  tpc_east_west_cent80 = new TH3D("tpc_east_west_cent80",";centrality;q^{TPC-E}_{2};q^{TPC-W}_{2}",80,0,80,100,0,10,100,0,10);

  tpc_pos_neg = new TH3D("tpc_pos_neg",";centrality;q^{TPC+}_{2};q^{TPC-}_{2}",16,0,16,100,0,10,100,0,10);
  tpc_pos_neg_cent80 = new TH3D("tpc_pos_neg_cent80",";centrality;q^{TPC+}_{2};q^{TPC-}_{2}",80,0,80,100,0,10,100,0,10);

  mike_test_east = new TH3D("mike_test_east",";centrality;q^{EPD-E}_{2};q^{TPC}_{2}",16,0,16,50,0,3,150,0,9);
  mike_test_west = new TH3D("mike_test_west",";centrality;q^{EPD-W}_{2};q^{TPC}_{2}",16,0,16,50,0,3,150,0,9);

  east_west_EP = new TH3D("east_west_EP",";centrality;#Psi^{E};#Psi^{W}",16,0,16,50,0,TMath::Pi(),50,0,TMath::Pi());

  EP_raw = new TH1D("EP_raw","",10,0,TMath::Pi());
  EP_weighted = new TH1D("EP_weighted","",10,0,TMath::Pi());

  tpcQ2_cent = new TH2D("tpcQ2_cent","",16,0,16,200,0,10);
  tpcQ2_cent80 = new TH2D("tpcQ2_cent80","",80,0,80,200,0,10);

  refmultcorr_cent = new TH2D("refmultcorr_cent","",16,0,16,1000,0,1000);
  refmultcorr_cent80 = new TH2D("refmultcorr_cent80","",80,0,80,1000,0,1000);

  // AUSTIN TESTS
  int range = 35;

  ajr_NumJets = new TH1D("ajr_NumJets", "Number of Jets per Event; Number of Jets in an Event; Counts", range, 0, range);
  ajr_Leading = new TH1D("ajr_Leading", "Leading Jet p_{T} Spectra; Leading Jet p_{T}; Counts", 65, 0., 65.);
  ajr_Subleading = new TH1D("ajr_Subleading", "Subleading Jet p_{T} Spectra; Subleading Jet p_{T}; Counts", 65, 0., 65.);
  ajr_JetpT = new TH2D("ajr_JetpT", "Jet Geometry (Cumulative p_{T}); #phi; #eta", 50, 0, 2*M_PI, 20, -1., 1.);
  ajr_q2_pT = new TH2D("ajr_q2_pT", "Jet p_{T} as a Function of q_{2}; TPC q_{2}; p_{T}", 10, 0, 5, 30, 0, 60);
  ajr_q2_Reproduce = new TH1D("ajr_q2_Reproduce", " ; p_{T, ch, jet}; Ratio (large/small q_{2})", 10, 0, 100);
  ajr_JetPhi = new TH1D("ajr_JetPhi", "Phi Spectrum of All Jets; #phi; Counts", 100, 0., 2*M_PI);
  ajr_JetEta = new TH1D("ajr_JetEta", "Eta Spectrum of All Jets; #eta; Counts", 50, -1., 1.);
  ajr_raw_jet_pT = new TH1D("ajr_raw_jet_pT", "All Raw Jet p_{T}", 120, 0, 60);
  ajr_corrected_leading_jet_pT = new TH1D("ajr_corrected_leading_jet_pT", "Area Subtraction, Leading", 65, 0., 65.);
  ajr_corrected_subleading_jet_pT = new TH1D("ajr_corrected_subleading_jet_pT", "Area Subtraction, Subleading", 65, 0., 65.);
  ajr_area_density = new TH1D("ajr_area_density", "#rho Area Density (GeV); Average Underlying Event Energy (GeV); Counts", 200, 0., 50.);
  ajr_meanAreaJets = new TH1D("ajr_meanAreaJets", "Mean Area of Jets Used to Compute Background Properties", 30, 0., 0.75);
  ajr_corrected_jet_pT = new TH1D("ajr_corrected_jet_pT", "All Corrected Jet p_{T}", 120, 0, 60);

  //for 30-40% centrality
  v2test = new TProfile("v2test",";q^{W}_{2};v_{2}^{TPC}",50,0,10,-1.0,1.0);
  v2corrtest = new TProfile("v2corrtest",";q^{W}_{2};v_{2}^{TPC}",50,0,10,-1.0,1.0);
  EPresfactor = new TProfile("EPresfactor",";q^{W}_{2};2<cos(2(#Psi_{E,2} - #Psi_{W,2}))>",50,0,10,-1.0,1.0);
  
  R2 = new TProfile("R2","#LT cos(2#Psi_{E,2}-2#Psi_{W,2} #GT (weighted and shifted)",16,-0.5,(double)16-0.5,-1.0,1.0);

  R2_q2_cent = new TProfile2D("R2_q2_cent","#LT cos(2#Psi_{E,2}-2#Psi_{W,2} #GT (weighted and shifted)",16,-0.5,(double)16-0.5,200,0,10,-1.0,1.0);
  R2_q2_cent_syst = new TProfile2D("R2_q2_cent_syst","#LT cos(2#Psi_{E,2}-2#Psi_{W,2} #GT (weighted and shifted)",16,-0.5,(double)16-0.5,200,0,10,-1.0,1.0);

  Q2res = new TProfile("Q2res","|q_{2,E}-q_{2,W}|/q_{2,W}",16,-0.5,(double)16-0.5,-1.0,1.0);
  /*
  for (int iTest = 0; iTest <= 15; ++ iTest) {
    R2s[iTest] = new TProfile(Form("R2_%iTest",iTest),"#LT cos(2#Psi_{E,2}-2#Psi_{W,2} #GT (weighted and shifted)",16,-0.5,(double)16-0.5,-1.0,1.0);
    Q2res[iTest] = new TProfile(Form("Q2_%iTest",iTest),"|q_{2,E} - q_{2,W}|/q_{2,W}",16,-0.5,(double)16-0.5,-1.0,1.0);
  }
  */
}

//-----------------------------------------------------------------------------
void ESEMaker::WriteHistograms() {
//  ZDCx_NumTracks->Write();

/*
  for (int i = 0; i <= 81; ++ i){
    Pt_Q2_fine[i]->Write();
    Pt_EPphi_Q2_fine[i]->Write();
    refmult_Q2_fine[i]->Write();
    refmult_Q2_fine_syst[i]->Write();
    Pt_Q2_fine_syst[i]->Write();
    Pt_EPphi_Q2_fine_syst[i]->Write();
  }
  for(int i=0;i<=17;i++){
    Pt_eta_phi_pos[i]->Write();
    Pt_eta_phi_neg[i]->Write();
    Pt_Q2[i]->Write();
    Pt_EPphi_Q2[i]->Write();
  }
  
  for (int i = 0; i <= 15; ++ i) {
    R2s[i]->Write();
    Q2res[i]->Write();
  }
  

  rand_test->Write();
  rand_atans_test->Write();
  
  prithwish_test->Write();
  tristan_test_X->Write();
  tristan_test_Y->Write();
  tristan_test_raw_X->Write();
  tristan_test_raw_Y->Write();
  mike_test_east->Write();
  mike_test_west->Write();

  tpc_east_west->Write();
  tpc_east_west_cent80->Write();
  tpc_pos_neg->Write();
  tpc_pos_neg_cent80->Write();
  
  helen_test->Write();
  mult_east_west->Write();
  mult_east_west_raw->Write();


  east_west_EP->Write();
  
  Q2res->Write();
  
  histVxy->Write();
  histVz->Write();
  histcut->Write();
  hist_refmultcorr_weight->Write();
  hist_refmultcorr_weight_1D->Write();
  hist_refmultcorr->Write();
  hist_refmult->Write();
  hist_refmultcorr_ptpos->Write();
  hist_refmultcorr_ptneg->Write();
  hist_refmultcorr1plus2_pt->Write();
  hist_for_sos->Write();
  hist_for_sos_nolog->Write();
  hist_for_sos_ref->Write();
  hist_for_sos_noarea->Write();
  hist_for_sos_normalized->Write();
  hist_refmult_btofmatch->Write();
  hist_refmult_refmultcorr->Write();
  //tests
  hist_refmultcorr_vz_lumi_weighted->Write();
  hist_refmult_vz_lumi_weighted->Write();
  hist_refmultcorr_vz_lumi->Write();
  hist_refmult_vz_lumi->Write();

  refmult_test1->Write();
  refmult_test2->Write();
  refmult_test3->Write();
  refmult_test4->Write();
  refmult_test5->Write();


  nev_bin->Write();
  rawQ2west_centX->Write();
  rawQ2west_centY->Write();
  rawQ2east_centX->Write();
  rawQ2east_centY->Write();
  rawQ2west_cent->Write();
  rawQ2east_cent->Write();
  weightQ2west_centX->Write();
  weightQ2west_centY->Write();
  weightQ2east_centX->Write();
  weightQ2east_centY->Write();
  weightQ2west_cent->Write();
  weightQ2east_cent->Write();

  EP_raw->Write();
  EP_weighted->Write();

  tpcQ2_cent->Write();

  refmultcorr_cent->Write();
  refmultcorr_cent80->Write();

  v2test->Write();
  v2corrtest->Write();
  EPresfactor->Write();
  R2->Write();
  //for R2 correction later
  R2_q2_cent->Write();
  R2_q2_cent_syst->Write();
  
  Q2_east_west_cent->Write();
*/
  histcut->Write();
  ajr_NumJets->Write();
  ajr_Leading->Write();
  ajr_Subleading->Write();
  ajr_JetpT->Write();
  ajr_q2_pT->Write();
  ajr_q2_Reproduce->Write();
  ajr_JetPhi->Write();
  ajr_JetEta->Write();
  ajr_raw_jet_pT->Write();  
  ajr_corrected_leading_jet_pT->Write();
  ajr_corrected_subleading_jet_pT->Write();
  ajr_area_density->Write();
  ajr_meanAreaJets->Write();
  ajr_corrected_jet_pT->Write();
}

//----------------------------------------------------------------------------- 
void ESEMaker::Clear(Option_t *opt) {
}


//-----------------------------------------------------------------------------
int ESEMaker::PicoSelect(StPicoEvent* mPicoEvent){
    RunId=mPicoEvent->runId();
    refmultCorr->init(RunId);
    if(refmultCorr->isBadRun(RunId)) {/*cout << "RUN " << RunId << " is bad" << endl;*/return 1;}	
    /*else {cout << "RUN " << RunId << " is good" << endl;}*/
//    if(mPicoEvent->ranking()<=0) return 2;
    mRefMult=mPicoEvent->refMult();
    btof=mPicoEvent->nBTOFMatch();
    
    mZDCx= mPicoEvent->ZDCx();
    
    Bfield = mPicoEvent->bField();
    mVertex = mPicoEvent->primaryVertex();
    mvz=(float) mVertex.z();
    refmultCorr->initEvent(mRefMult,mvz,mZDCx);
    
    //no pileup correction so not calling it anymore
    //if(refmultCorr->isPileUpEvent(mRefMult,btof,mvz))return kStOK;
    
    ref_corr=refmultCorr->getRefMultCorr();

    refmult_test1->Fill(mRefMult,ref_corr);
    double vr=(double)mPicoEvent->primaryVertex().Perp(); 
    if(vr>=2)return 2;
    refmult_test2->Fill(mRefMult,ref_corr);
    
    /*checking trigger ids
    cout << "start trigger ids = " << endl;
    for (int i = 0; i < mPicoEvent->triggerIds().size(); ++ i) {
      cout << mPicoEvent->triggerIds()[i] << endl;
    }
    cout << "end trigger ids" << endl;*/
    
    //if((mPicoEvent->isTrigger(/*600221*/600001))==0 && (mPicoEvent->isTrigger(600011/*600231*/))==0 && (mPicoEvent->isTrigger(600021/*600222*/)==0) &&(mPicoEvent->isTrigger(600031/*600232*/)==0) ) {
    if ((mPicoEvent->isTrigger(700001))==0) {//zdcmb for AuAu2019 200 GeV
      //cout << "no correct VPDMB triggers" << endl;
      //cout << "no correct triggers (mPicoEvent->IsTrigger(6000x1) == 0)" << endl;
      return 3;	
    }
    refmult_test3->Fill(mRefMult,ref_corr);
    zvert=(double)mPicoEvent->primaryVertex().z();
    if(!(zvert<zmax && zvert>zmin)) return 4;
    refmult_test4->Fill(mRefMult,ref_corr);
    if(TMath::Abs(zvert - mPicoEvent->vzVpd()) > 3.0) return 5;
    refmult_test5->Fill(mRefMult,ref_corr);
    return 0;

}





//-----------------------------------------------------------------------------
Bool_t ESEMaker::AcceptJetTrack(StPicoTrack *trk, Float_t B, TVector3 Vert) {
    double pi = 1.0*TMath::Pi();
    TVector3 mTrkMom;
    if(doUsePrimTracks) {
        if(!(trk->isPrimary())) return kFALSE;
        mTrkMom = trk->pMom();
    } else {
        mTrkMom = trk->gMom(Vert, B);
    }
    if(doUseTofMatch){
	if(!(trk->isTofTrack()))return kFALSE;
    }
    double pt = mTrkMom.Perp();
    double phi = mTrkMom.Phi();
    double eta = mTrkMom.PseudoRapidity();

    double dca = (trk->gDCA (mPicoEvent->primaryVertex())).Mag();
    int nHitsFit = trk->nHitsFit();
    int nHitsMax = trk->nHitsMax();
    double nHitsRatio = 1.0*nHitsFit/nHitsMax;


    if(pt < fMinJetTrackPt) return kFALSE;
    if(pt > fMaxJetTrackPt) return kFALSE;
    if((eta < fJetTrackEtaMin) || (eta > fJetTrackEtaMax)) return kFALSE;
    if(phi < 0)    phi+= 2*pi;
    if(phi > 2*pi) phi-= 2*pi;
    if((phi < fJetTrackPhiMin) || (phi > fJetTrackPhiMax)) return kFALSE;

    if(dca > fJetTrackDCAcut)            return kFALSE;
    if(nHitsFit < fJetTracknHitsFit)     return kFALSE;
    if(nHitsRatio < fJetTracknHitsRatio) return kFALSE;
    return kTRUE;
}
//-----------------------------------------------------------------------------



int ESEMaker::PtTrigger(){
    int flag = 0;
    int n = mPicoDst->numberOfTracks();
    for (int i = 0; i < n; i++) {
    	StPicoTrack* mtrack = mPicoDst->track(i);
        double mPt = mtrack->pMom().Perp();
        if(mPt > 30 && mtrack->isPrimary() == true) return -1;
        if(mPt > 9 && mtrack->isPrimary() == true) flag = 1;
    }
    return flag;
}
//-----------------------------------------------------------------------------

//-----------------------------------------------------------------------------
//copied this from the EPD code: https://www.star.bnl.gov/webdata/dox/html/StEpdEpFinder_8cxx_source.html
double GetPsiInRange(double Qx, double Qy, int order){
  double temp;
  if ((Qx==0.0)||(Qy==0.0)) temp=-999;
  else {
    temp = atan2(Qy,Qx)/((double)order);
    double AngleWrapAround = 2.0*TMath::Pi()/(double)order;
    if (temp<0.0) temp+= AngleWrapAround;
    else if (temp>AngleWrapAround) temp -= AngleWrapAround;
  }
  return temp;
}


Int_t ESEMaker::Make() {

TH1::SetDefaultSumw2(true);
TH2::SetDefaultSumw2(true);
TH3::SetDefaultSumw2(true);
if(!mPicoDstMaker) {
    LOG_WARN << " No PicoDstMaker! Skip! " << endm;
    return kStWarn;
}
mPicoDst = mPicoDstMaker->picoDst();
if(!mPicoDst) {
    LOG_WARN << " No PicoDst! Skip! " << endm;
    return kStWarn;
}
StPicoTrack* mtrack;

vector<fastjet::PseudoJet> FJ_Inputs;

//StPicoEvent* mPicoEvent;
double pi0mass = 0.13957;
//const int BbcMax=24;
int n=mPicoDst->numberOfTracks();
int mult=0;
double mPt;
//int runid;
// float mvx, mvy, mvz;

mPicoEvent = static_cast<StPicoEvent*>(mPicoDst->event());
if(!mPicoEvent) {
    LOG_WARN << " No PicoEvent! Skip! " << endm;
    return kStWarn;
}

int mselect=PicoSelect(mPicoEvent);
histcut->Fill(mselect);
if(mselect!=0) return kStOK;

int cent16=refmultCorr->getCentralityBin16();
int cent80= FindCent80(ref_corr); //refmultCorr->getCentralityBin80();
double evt_weight=refmultCorr->getWeight();

//cout << "testing refmult and centrality concepts: " << ref_corr << " " << cent80 << " " << cent16 << " " << evt_weight << endl;

//evt_weight=1;
if(cent16==-1 && ref_corr >= 5000) cent16=-2;
//cout<<"Original Ref = "<<mRefMult<<" cent16 = "<<cent16<<" weight = "<<evt_weight<<endl;
hist_refmultcorr_weight->Fill(ref_corr,evt_weight);
 hist_refmultcorr_weight_1D->Fill(ref_corr,evt_weight);
 hist_refmultcorr->Fill(ref_corr);
 hist_refmult->Fill(mRefMult);
 
bool NineGeVTrig=false;
int pttrig=PtTrigger();
if(NineGeVTrig==false){
        if(pttrig==0)
        pttrig=1;
}

if ( pttrig == 1 ) {

    mvx=(float) mVertex.x();
    mvy=(float) mVertex.y();
    zvert=mvz;
    yvert=mvy;
    xvert=mvx;
    histVxy->Fill(mvx,mvy,evt_weight);
    histVz->Fill(mvz,evt_weight);
    
    hist_refmultcorr_vz_lumi_weighted->Fill(ref_corr,mvz,mZDCx,evt_weight);
    hist_refmultcorr_vz_lumi->Fill(ref_corr,mvz,mZDCx);
    hist_refmult_vz_lumi_weighted->Fill(mRefMult,mvz,mZDCx,evt_weight);
    hist_refmult_vz_lumi->Fill(mRefMult,mvz,mZDCx);
    

    nev_bin->Fill(cent16,evt_weight);
    
    hist_refmult_btofmatch->Fill(btof,mRefMult);

    hist_refmult_refmultcorr->Fill(mRefMult,ref_corr);

    //IM 2/14/2023
    TVector3 PV (mvx,mvy,mvz);
    //for specifically the EpFinder definition which doesn't like negatives
    //double safe_cent16;
    //if (cent16 < 0) {return 0;}
    if (cent16 < 0) { /*cout << "unsafe cent: " << cent16 << " " << mRefMult << endl;*/ return 0; } //cent16 = 0; }

    StEpdEpInfo result = mEpFinder->Results(mEpdHits,PV,cent16);

    double raw_EP_phi = result.EastRawPsi(2);
    double EP_phi = result.EastPhiWeightedAndShiftedPsi(2);//Could use "Full" but then potential autocorrelation with q2 determination
    EP_raw->Fill(raw_EP_phi,evt_weight);
    EP_weighted->Fill(EP_phi,evt_weight);

    east_west_EP->Fill(cent16,result.EastPhiWeightedAndShiftedPsi(2), result.WestPhiWeightedAndShiftedPsi(2), evt_weight);

    double EP_phi_syst = result.WestPhiWeightedAndShiftedPsi(2);//Could use "Full" but then potential autocorrelation with q2 determination

    rawQ2west_centX->Fill(cent16,result.WestRawQ(2).X(),evt_weight);
    rawQ2west_centY->Fill(cent16,result.WestRawQ(2).Y(),evt_weight);
    rawQ2east_centX->Fill(cent16,result.EastRawQ(2).X(),evt_weight);
    rawQ2east_centY->Fill(cent16,result.EastRawQ(2).Y(),evt_weight);
    double Q2vecWest_squared = pow(result.WestRawQ(2).X(),2) + pow(result.WestRawQ(2).Y(),2);
    double Q2vecEast_squared = pow(result.EastRawQ(2).X(),2) + pow(result.EastRawQ(2).Y(),2);
    double Q2vecWest = sqrt(Q2vecWest_squared);
    double Q2vecEast = sqrt(Q2vecEast_squared);
    double Q2vecWest_scaled = Q2vecWest*sqrt(result.WestSumWeightsRaw(2));//(double) sqrt(StPicoDst::numberOfEpdHits()); //is this correct multiplicity? need to verify
    double Q2vecEast_scaled = Q2vecEast*sqrt(result.EastSumWeightsRaw(2));//(double) sqrt(StPicoDst::numberOfEpdHits());//mRefMult //is this correct multiplicity? need to verify
    rawQ2west_cent->Fill(cent16,Q2vecWest_scaled,evt_weight);
    rawQ2east_cent->Fill(cent16,Q2vecEast_scaled,evt_weight);//1/M normalization is included, but I want 1/sqrt(M)

    weightQ2west_centX->Fill(cent16,result.WestPhiWeightedQ(2).X(),evt_weight);
    weightQ2west_centY->Fill(cent16,result.WestPhiWeightedQ(2).Y(),evt_weight);
    weightQ2east_centX->Fill(cent16,result.EastPhiWeightedQ(2).X(),evt_weight);
    weightQ2east_centY->Fill(cent16,result.EastPhiWeightedQ(2).Y(),evt_weight);

    double weightQ2vecWest_squared = pow(result.WestPhiWeightedQ(2).X(),2) + pow(result.WestPhiWeightedQ(2).Y(),2);
    double weightQ2vecEast_squared = pow(result.EastPhiWeightedQ(2).X(),2) + pow(result.EastPhiWeightedQ(2).Y(),2);
    double weightQ2vecWest = sqrt(weightQ2vecWest_squared);
    double weightQ2vecEast = sqrt(weightQ2vecEast_squared);
    double weightQ2vecWest_scaled = weightQ2vecWest*sqrt(result.WestSumWeightsPhiWeighted(2));
    double weightQ2vecEast_scaled = weightQ2vecEast*sqrt(result.EastSumWeightsPhiWeighted(2));
    weightQ2west_cent->Fill(cent16,weightQ2vecWest_scaled,evt_weight);
    weightQ2east_cent->Fill(cent16,weightQ2vecEast_scaled,evt_weight);

    Q2_east_west_cent->Fill(cent16,weightQ2vecEast_scaled,weightQ2vecWest_scaled,evt_weight);

    tristan_test_X->Fill(cent16,result.EastPhiWeightedQ(2).X()*result.EastSumWeightsPhiWeighted(2),result.WestPhiWeightedQ(2).X()*result.WestSumWeightsPhiWeighted(2),evt_weight);
    tristan_test_Y->Fill(cent16,result.EastPhiWeightedQ(2).Y()*result.EastSumWeightsPhiWeighted(2),result.WestPhiWeightedQ(2).Y()*result.WestSumWeightsPhiWeighted(2),evt_weight);
    tristan_test_raw_X->Fill(cent16,result.EastRawQ(2).X()*result.EastSumWeightsRaw(2),result.WestRawQ(2).X()*result.WestSumWeightsRaw(2),evt_weight);
    tristan_test_raw_Y->Fill(cent16,result.EastRawQ(2).Y()*result.EastSumWeightsRaw(2),result.WestRawQ(2).Y()*result.WestSumWeightsRaw(2),evt_weight);

    helen_test->Fill(cent16,result.EastPhiWeightedQ(2).Y()/(double)result.EastPhiWeightedQ(2).X(),result.WestPhiWeightedQ(2).Y()/(double)result.WestPhiWeightedQ(2).X(),evt_weight);

    mult_east_west->Fill(cent16,result.EastSumWeightsPhiWeighted(2),result.WestSumWeightsPhiWeighted(2));
    mult_east_west_raw->Fill(cent16,result.EastSumWeightsRaw(2),result.WestSumWeightsRaw(2));

    prithwish_test->Fill(cent16,TMath::ATan2(result.EastPhiWeightedQ(2).Y(),result.EastPhiWeightedQ(2).X()),TMath::ATan2(result.WestPhiWeightedQ(2).Y(),result.WestPhiWeightedQ(2).X()),evt_weight);

    R2->Fill((double)cent16, cos((double)2*(result.EastPhiWeightedAndShiftedPsi(2)-result.WestPhiWeightedAndShiftedPsi(2))));
    //R2 for later correction
    R2_q2_cent->Fill((double)cent16,weightQ2vecWest_scaled, cos((double)2*(result.EastPhiWeightedAndShiftedPsi(2)-result.WestPhiWeightedAndShiftedPsi(2))));
    R2_q2_cent_syst->Fill((double)cent16,weightQ2vecEast_scaled, cos((double)2*(result.WestPhiWeightedAndShiftedPsi(2)-result.EastPhiWeightedAndShiftedPsi(2))));

    Q2res->Fill((double)cent16,abs(weightQ2vecEast_scaled-weightQ2vecWest_scaled)/(double)weightQ2vecWest_scaled,evt_weight);

    refmultcorr_cent->Fill(cent16,ref_corr,evt_weight);
    refmultcorr_cent80->Fill(cent80,ref_corr,evt_weight);

    refmult_Q2_fine[79-cent80]->Fill(ref_corr,weightQ2vecWest_scaled,evt_weight);
    refmult_Q2_fine_syst[79-cent80]->Fill(ref_corr,weightQ2vecEast_scaled,evt_weight);

    // From tracks
    double Q2x = 0.0;
    double Q2y = 0.0;
    int multiplicity = 0;
    double Q2x_e = 0.0;
    double Q2y_e = 0.0;
    int multiplicity_e = 0;
    double Q2x_w = 0.0;
    double Q2y_w = 0.0;
    int multiplicity_w = 0;
    double Q2x_pos = 0.0;
    double Q2y_pos = 0.0;
    int multiplicity_pos = 0;
    double Q2x_neg = 0.0;
    double Q2y_neg = 0.0;
    int multiplicity_neg = 0;

    double v2sum = 0.0;
    //float trackminpt=0.2;

    double pTsum = 0.0;



// TRACK LOOP
for (int i = 0; i < n; i++) {
	
    mtrack = mPicoDst->track(i);
    mPt = mtrack->pMom().Perp();
    //when I only check isPrimary, charge!=0, and abs(eta) < 1, I get the same multiplicity as refmult1+refmult2, so this works as expected.
    //removed the check: "mPt > trackminpt" because it's being done in AcceptJetTrack (along with checking the trackmaxpt requirement)

    // Choose good tracks to cluster into jets:   Charged, primary, and passes geometrical cuts
    if ( mtrack->isPrimary() && mtrack->charge() != 0 && AcceptJetTrack(mtrack, Bfield, mVertex) ) {

	double px = mtrack->pMom().x();
	double py = mtrack->pMom().y();
	double pz = mtrack->pMom().z();
	double E = ( px*px + py*py + pz*pz + pi0mass*pi0mass );
	FJ_Inputs.push_back( fastjet::PseudoJet( px, py, pz, E ) );

	    short chg=mtrack->charge();
	    float eta=mtrack->pMom().Eta();
	    float phi=mtrack->pMom().Phi();
          //float energy=sqrt(mtrack->pMom().Mag()*mtrack->pMom().Mag()+pi0mass*pi0mass);
	    
	    if ( phi < 0 )
		phi += 2*TMath::Pi();
	    double trk_weight = evt_weight / (2*TMath::Pi()*mPt);

	    //determining TPC q2, continued
	    multiplicity++;
	    Q2x += cos(2 * phi);
	    Q2y += sin(2 * phi);

	    pTsum += mPt;
	    
	    if ( eta < 0 ) {
	      multiplicity_e++;
	      Q2x_e += cos(2*phi);
	      Q2y_e += sin(2*phi);
	    }
	    if ( eta > 0 ) {
	      multiplicity_w++;
	      Q2x_w += cos(2*phi);
	      Q2y_w += sin(2*phi);
	    }
	    if ( chg < 0 ) {
              multiplicity_neg++;
              Q2x_neg += cos(2*phi);
              Q2y_neg += sin(2*phi);
            }
      	    if (chg > 0) {
              multiplicity_pos++;
              Q2x_pos += cos(2*phi);
              Q2y_pos += sin(2*phi);
            }
  
      //track spectra vs. event Q2                                                                                                              
      Pt_Q2[15-cent16]->Fill(mPt,weightQ2vecWest_scaled,trk_weight);                                                                 
      Pt_Q2_fine[79-cent80]->Fill(mPt,weightQ2vecWest_scaled,trk_weight);                                                             
      Pt_Q2_fine_syst[79-cent80]->Fill(mPt,weightQ2vecEast_scaled,trk_weight);

      //currently uncorrected for reaction plane resolution
	    //get difference in range 0-2pi
	    double phidiff = fmod(phi - EP_phi, 2*TMath::Pi());
	    if (phidiff < 0) { phidiff += 2*TMath::Pi(); }
	      
	    double phidiff_syst = fmod(phi - EP_phi_syst, 2*TMath::Pi());
	    if (phidiff_syst < 0) { phidiff_syst += 2*TMath::Pi(); }  
	      
	    //real v2?
	    v2sum += cos(2*(phidiff));

      Pt_EPphi_Q2[15-cent16]->Fill(mPt,phidiff,weightQ2vecWest_scaled,trk_weight);
      Pt_EPphi_Q2_fine[79-cent80]->Fill(mPt,phidiff,weightQ2vecWest_scaled,trk_weight);
      Pt_EPphi_Q2_fine_syst[79-cent80]->Fill(mPt,phidiff_syst,weightQ2vecEast_scaled,trk_weight);
      
      hist_refmultcorr1plus2_pt->Fill(ref_corr + mPicoEvent->refMult2(),mPt,evt_weight); //refcorr and refcorr2 together give total corrected multiplicity inside eta < 1 (refmult2 is uncorrected in StRefMultCorr)


	    if(chg>0){
	      Pt_eta_phi_pos[15-cent16]->Fill(mPt,eta,phi,trk_weight);
		    hist_refmultcorr_ptpos->Fill(ref_corr,mPt,evt_weight);
	    }
	    else if(chg<0){
		    Pt_eta_phi_neg[15-cent16]->Fill(mPt,eta,phi,trk_weight);
		    hist_refmultcorr_ptneg->Fill(ref_corr,mPt,evt_weight);
	    }
	    else{
		    cout<<"What??"<<endl;
	    }

	}
 }
// END OF TRACK LOOP

// START JET CLUSTERING:

	double R = 0.4;
	vector<fastjet::PseudoJet> sortedJets;
	vector<fastjet::PseudoJet> subtracted_jets;	

        // Parameters: (Anti-kT algorithm, jet radius R, Recombination Scheme, FastJet Strategy)
        fastjet::JetDefinition*jetDef = new fastjet::JetDefinition(fastjet::antikt_algorithm, R, fastjet::E_scheme, fastjet::Best);
	fastjet::JetDefinition jetSubtractDef (fastjet::kt_algorithm, R, fastjet::E_scheme, fastjet::Best);
	fastjet::AreaDefinition jetArea (fastjet::active_area_explicit_ghosts, fastjet::GhostedAreaSpec(2.0));
	// fastjet::AreaDefinition*jetArea = new fastjet::AreaDefinition(fastjet::active_area, fastjet::GhostedAreaSpec(4.5));
	fastjet::Selector jetSelect( fastjet::SelectorAbsEtaMax(1.0)*(!fastjet::SelectorNHardest(2)) );             // SelectorAbsEtaMax(1.0)

	fastjet::JetMedianBackgroundEstimator*bge = new fastjet::JetMedianBackgroundEstimator(jetSelect, jetSubtractDef, jetArea);
	bge->set_particles(FJ_Inputs);
	
	fastjet::Subtractor subtractor = fastjet::Subtractor(bge);
	subtractor.set_use_rho_m(true);
	subtractor.set_safe_mass(true);

	double rho = bge->rho();
	ajr_area_density->Fill(rho);
	ajr_meanAreaJets->Fill( bge->mean_area() );	

        //fastjet::ClusterSequence clustSeq(FJ_Inputs, *jetDef);
	fastjet::ClusterSequenceArea clust_seq(FJ_Inputs, *jetDef, jetArea);

        // was 0.2 GeV
	//sortedJets = sorted_by_pt( clustSeq.inclusive_jets( 0.5 ) );
	sortedJets = sorted_by_pt( clust_seq.inclusive_jets( 0.5 ) );
	subtracted_jets = subtractor( sortedJets );

	ajr_NumJets->Fill( sortedJets.size() );
        if ( sortedJets.size() != 0 ) {
	  ajr_Leading->Fill( sortedJets[0].pt() );
	  ajr_corrected_leading_jet_pT->Fill( subtracted_jets[0].pt() );
	  ajr_Subleading->Fill( sortedJets[1].pt() );
	  ajr_corrected_subleading_jet_pT->Fill( subtracted_jets[1].pt() );
        }	

	for (int j = 0; j < sortedJets.size(); j++) {
	    ajr_raw_jet_pT->Fill( sortedJets[j].pt() );
	    ajr_corrected_jet_pT->Fill( subtracted_jets[j].pt() );
	    ajr_JetpT->Fill( sortedJets[j].phi(), sortedJets[j].eta(), sortedJets[j].pt() );
	    ajr_JetPhi->Fill( sortedJets[j].phi() );
  	    ajr_JetEta->Fill( sortedJets[j].eta() );
	}





 
    v2sum /= (double) multiplicity;
    pTsum /= (double) multiplicity;
   // cout << "test: " << multiplicity << " " << cent16 << " " << FindAperp(cent16) << " " << pTsum << endl;
    //cout << "log(test): " << log10(multiplicity/ (double) FindAperp(cent16)) << " " << log10(pTsum) << endl;
    hist_for_sos->Fill(log10(multiplicity/ (double) FindAperp(cent16) ), log10(pTsum), evt_weight);
    hist_for_sos_nolog->Fill(multiplicity/ (double) FindAperp(cent16), pTsum, evt_weight);
    hist_for_sos_normalized->Fill(multiplicity/(double)7.94447925507286300e02, pTsum/(double)6.30713459598189474e-01, evt_weight);//magic numbers for this quick test
    hist_for_sos_noarea->Fill(multiplicity, pTsum, evt_weight);
    if (cent16 == 14 || cent16 == 15) {
      hist_for_sos_ref->Fill(multiplicity, pTsum, evt_weight);
    }
    //20-30% centrality
    //if (cent16 == 10 || cent16 == 11) {
    //30-40% centrality
    if (cent16 == 8 || cent16 == 9) {
      v2test->Fill(weightQ2vecWest_scaled,v2sum,evt_weight);
      v2corrtest->Fill(weightQ2vecWest_scaled,2*cos((double)2*(result.EastPhiWeightedAndShiftedPsi(2)-result.WestPhiWeightedAndShiftedPsi(2)))*v2sum/*cos(2*(phidiff))*/,evt_weight);
      EPresfactor->Fill(weightQ2vecWest_scaled,2*cos((double)2*(result.EastPhiWeightedAndShiftedPsi(2)-result.WestPhiWeightedAndShiftedPsi(2))));
    }

    //after loop over tracks
    //determining TPC q2, continued
    double q2_tpc = TMath::Sqrt(Q2x * Q2x + Q2y * Q2y) / sqrt((double)multiplicity);
    double q2_tpc_east = TMath::Sqrt(Q2x_e * Q2x_e + Q2y_e * Q2y_e) / sqrt((double)multiplicity_e);
    double q2_tpc_west = TMath::Sqrt(Q2x_w * Q2x_w + Q2y_w * Q2y_w) / sqrt((double)multiplicity_w);
    double q2_tpc_pos = TMath::Sqrt(Q2x_pos * Q2x_pos + Q2y_pos * Q2y_pos) / sqrt((double)multiplicity_pos);
    double q2_tpc_neg = TMath::Sqrt(Q2x_neg * Q2x_neg + Q2y_neg * Q2y_neg) / sqrt((double)multiplicity_neg);


    for (int j = 0; j < sortedJets.size(); j++) {
          ajr_q2_pT->Fill( q2_tpc, sortedJets[j].pt(), 1 ); }

//    q_two_vec.push_back( q2_tpc );   


    tpcQ2_cent->Fill(cent16,q2_tpc,evt_weight);
    tpcQ2_cent80->Fill(cent80,q2_tpc,evt_weight);
    
    tpc_east_west->Fill(cent16,q2_tpc_east,q2_tpc_west,evt_weight);
    tpc_pos_neg->Fill(cent16,q2_tpc_pos,q2_tpc_neg,evt_weight);
    tpc_east_west_cent80->Fill(cent80,q2_tpc_east,q2_tpc_west,evt_weight);
    tpc_pos_neg_cent80->Fill(cent80,q2_tpc_pos,q2_tpc_neg,evt_weight);

    mike_test_west->Fill(cent16,weightQ2vecWest_scaled,q2_tpc,evt_weight);
    mike_test_east->Fill(cent16,weightQ2vecEast_scaled,q2_tpc,evt_weight);
    
// END 'if (pttrig == 1)' Loop
}
return kStOK;

// END Int_t ESEMaker::Make() method Loop
}


