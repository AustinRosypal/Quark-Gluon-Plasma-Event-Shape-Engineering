#ifndef ESEMaker_h
#define ESEMaker_h

#include "StMaker.h"

#include <set>
#include <map>
#include "St_db_Maker/St_db_Maker.h"
#include "StRoot/StPicoEvent/StPicoTrack.h"
#include "StRoot/StPicoEvent/StPicoEvent.h"
#include "StRoot/StPicoDstMaker/StPicoDstMaker.h"
#include "StRoot/StPicoEvent/StPicoDst.h"
#include "StRoot/StRefMultCorr_ESE/StRefMultCorr.h"
#include "StRoot/StRefMultCorr_ESE/CentralityMaker.h"
#include "StRoot/StEpdUtil/StEpdEpFinder.h"
class StPicoDst;
class StPicoDstMaker;
class StPicoEvent;
class TString;
class TH1F;
class TH2F;
class TH3F;
class TH1I;
class TH2I;
class TH2D;
class TH3D;
class TF2;
class TProfile;
class TProfile2D;
class StRefMultCorr;
class ESEMaker : public StMaker {
  public:

    ESEMaker(const char *name, StPicoDstMaker *picoMaker, const char *outName);
    virtual ~ESEMaker();
    
    virtual Int_t Init();
    virtual Int_t Make();
    virtual void  Clear(Option_t *opt="");
    virtual Int_t Finish();
    void    DeclareHistograms();
    void    WriteHistograms();

    int     PicoSelect(StPicoEvent* mevent);
    
    int     PtTrigger();
    double  FindAperp(int);
    int     FindCent(int);
    int     FindCent80(int);
    Bool_t  AcceptJetTrack(StPicoTrack *trk, Float_t B, TVector3 Vert);

    void    SetJetTrackEtaRange(Double_t etmi, Double_t etma) { fJetTrackEtaMin = etmi; fJetTrackEtaMax = etma; }
    void    SetJetTrackPhiRange(Double_t ptmi, Double_t ptma) { fJetTrackPhiMax = ptmi; fJetTrackPhiMax = ptma; } 
    void    SetJetTrackDCAcut(Double_t d) { fJetTrackDCAcut   = d; }
    void    SetJetTracknHitsFit(Double_t h) { fJetTracknHitsFit = h; }
//    void    SetMinJetTowerE(Double_t min)              { mTowerEnergyMin = min;}

    Double_t 	GetJetTrackEtaMin() { return fJetTrackEtaMin    ; }
    Double_t   	GetJetTrackEtaMax() { return fJetTrackEtaMax    ; }
    Double_t   	GetJetTrackPhiMin() { return fJetTrackPhiMin    ; }
    Double_t   	GetJetTrackPhiMax() { return fJetTrackPhiMax    ; }

  protected:
    Double_t               fMinJetTrackPt; //New
    Double_t               fMaxJetTrackPt; //New
    bool                 doUsePrimTracks;//New
    bool                 doUseTofMatch;//New
    Double_t               fJetTrackEtaMin;//New
    Double_t               fJetTrackEtaMax;//New
    Double_t               fJetTrackPhiMin;//New
    Double_t               fJetTrackPhiMax;//New
    Double_t               fJetTrackDCAcut;//New
    Int_t                  fJetTracknHitsFit;//New
    Double_t               fJetTracknHitsRatio;//New
    Double_t               Bfield; // event Bfield
    TVector3		   mVertex; // event vertex 3-vector
    Float_t		   mZDCx;
    int			   mRefMult;
    int                    RunId;//used to be private
    int		           runid;//used to be private
    double                 ref_corr;
    double                 ref_corr2; //test
    int                    btof;
    float                  mvx, mvy, mvz;
    double                 zvert,xvert,yvert; //moved from public
    
 private:

    StRefMultCorr  *refmultCorr;
    StRefMultCorr  *refmultCorr2;//temp
    StPicoEvent    *mPicoEvent;
    StPicoDstMaker *mPicoDstMaker;
    StPicoDst      *mPicoDst;
    TClonesArray   *mEpdHits;
    StEpdEpFinder  *mEpFinder;
    const char* mProfile;


    TString    	mOutName;

    TH3D* prithwish_test;
    TH3D* tristan_test_X;
    TH3D* tristan_test_Y;
    TH3D* tristan_test_raw_X;
    TH3D* tristan_test_raw_Y;
    TH3D* mike_test_east;
    TH3D* mike_test_west;

    TH3D* tpc_east_west;
    TH3D* tpc_east_west_lowpt;
    TH3D* tpc_east_west_cent80;
    TH3D* tpc_pos_neg;
    TH3D* tpc_pos_neg_cent80;

    TH3D* helen_test;
    TH3D* mult_east_west;
    TH3D* mult_east_west_raw;

    TF2* f;
    TH2D* rand_test;
    TH2D* rand_atans_test;
    
    TH3D* east_west_EP;
    TH3D* east_west_EP_lowpt;

    TH3D* Pt_eta_phi_pos[18];
    TH3D* Pt_eta_phi_neg[18];
    TH2D* Pt_Q2[18];
    TH3D* Pt_EPphi_Q2[18];

    TH2D* Pt_Q2_fine[82];
    TH2D* Pt_Q2_fine_syst[82];
    TH2D* refmult_Q2_fine[82];
    TH2D* refmult_Q2_fine_syst[82];
    TH3D* Pt_EPphi_Q2_fine[82];
    TH3D* Pt_EPphi_Q2_fine_syst[82];
    /*
    TProfile* R2s[16];
    TProfile* Q2res[16];
    */
    
    TProfile* Q2res;
    
    TH2D* hist_refmult_btofmatch;
    TH2D* hist_refmult_refmultcorr;
    TH2D* hist_refmultcorr_weight;
    TH1D* hist_refmultcorr_weight_1D;
    TH2D* hist_refmultcorr_ptpos;     
    TH2D* hist_refmultcorr_ptneg;     
    TH2D* hist_refmultcorr1plus2_pt;
    TH2D* hist_for_sos;
    TH2D* hist_for_sos_nolog;
    TH2D* hist_for_sos_ref;
    TH2D* hist_for_sos_noarea;
    TH2D* hist_for_sos_normalized;
    TH1D* hist_refmultcorr;
    TH1D* hist_refmult;
    
    //tests
    TH3D* hist_refmultcorr_vz_lumi_weighted;
    TH3D* hist_refmult_vz_lumi_weighted;
    TH3D* hist_refmultcorr_vz_lumi;
    TH3D* hist_refmult_vz_lumi;
    
    TH2D* refmult_test1;
    TH2D* refmult_test2;
    TH2D* refmult_test3;
    TH2D* refmult_test4;
    TH2D* refmult_test5;

    TH2D* histVxy;                  
    TH1D* histVz;
    TH1I* histcut;
    TH1D* nev_bin;
    TH2D* rawQ2west_centX; //IM 2/14/2023
    TH2D* rawQ2west_centY;
    TH2D* rawQ2east_centX;
    TH2D* rawQ2east_centY;
    TH2D* rawQ2west_cent;
    TH2D* rawQ2east_cent;
    TH2D* weightQ2west_centX;
    TH2D* weightQ2west_centY;
    TH2D* weightQ2east_centX;
    TH2D* weightQ2east_centY;
    TH2D* weightQ2west_cent;
    TH2D* weightQ2east_cent;
    
    TH2D* tpcQ2_cent;
    TH2D* tpcQ2_cent80;
    
    TH2D* refmultcorr_cent;
    TH2D* refmultcorr_cent80;

    TProfile* R2;
    TProfile* v2test;
    TProfile* v2corrtest;
    TProfile* EPresfactor;

    TProfile2D* R2_q2_cent;
    TProfile2D* R2_q2_cent_syst;

    TH1D* EP_raw;
    TH1D* EP_weighted;
    
    TH3D* Q2_east_west_cent;
  
    // AUSTIN Tests 
    TH1D* ajr_NumJets;
    TH1D* ajr_Leading;
    TH1D* ajr_Subleading;
    TH2D* ajr_JetpT;
    TH2D* ajr_q2_pT; 
    TH1D* ajr_q2_Reproduce;
    TH1D* ajr_JetPhi;
    TH1D* ajr_JetEta;
    TH1D* ajr_raw_jet_pT;
    TH1D* ajr_corrected_leading_jet_pT;
    TH1D* ajr_corrected_subleading_jet_pT;
    TH1D* ajr_area_density;
    TH1D* ajr_meanAreaJets;
    TH1D* ajr_corrected_jet_pT;
    //fastjet::Selector jet_selector;
    //fastjet::JetMedianBackgroundEstimator *jet_background_estimator;
    //fastjet::Subtractor jet_background_subtractor;
    //fastjet::ClusterSequenceArea *cluster_sequence;


    ClassDef(ESEMaker, 1)
};

#endif
