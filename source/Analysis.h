#ifndef _ANALYSIS_
#define _ANALYSIS_
#include "Particle.h"


//SETTINGS CHECK BEFORE EVERY RUN
#define PARTICLE_PAIR_TYPE_TO_CONSIDER 0 // 0 - p-p, 1 - d-d, 2 - p-d

// ----------------------------------------
#define CENTRALITY_CLASSES_NUMBER 3 //1 - 0-40 centralities into same array, anything more than 1 is described in constructor
#define SIG 0
#define BG 1
#define TARGET_PARTICLE 0 //DO NOT TOUCH THAT
#define PLATES_NUMBER 15 //always stays 15

namespace ILH {

    struct Event {
        Long64_t eventID;

        std::vector<ILH::Particle> particles;

        Int_t centrality;
        Int_t plate;
    };

    class Analysis{


        //------------------------------------- analysis histograms---------------------------------------------------

        TH2D* hist_flagFill[CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_flagFill_BG[CENTRALITY_CLASSES_NUMBER];

        //---------- pair histograms

        TH2D* hist_dphi_dtheta                      [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_beta_mom                         [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH1D* hist_Signal                         [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_correlationFunction              [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH2D* hist_kt_kstar                         [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH2D* hist_dphi_dtheta_BG                   [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_beta_mom_BG                      [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH1D* hist_Background                      [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_correlationFunction_BG           [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        //mdc wire stuff
        TH2D* hist_qinv_wires;
        TH2D* hist_qinv_wires_BG;
        TH1D* hist_wireDistance                  [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_wireDistance_BG               [FLAGS_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH1D* hist_pair_count_total;
        TH1D* hist_pairs_count_confirmed;


        TRandom* m_RNG;

        void m_InsertIntoHist(ILH::Particle a, ILH::Particle b, int cent, int sigOrBG);

        //returns true for particle pair that muches current PARTICLE_PAIR_TYPE_TO_CONSIDER mixing
        bool m_MixingParticleCheck(ILH::Particle& a, ILH::Particle& b); 

        void Mixing(int cent, int plate);

    public:
         // ---------- global histograms -------------------------------------------------
        TH3D* hist_px_py_pz;
        TH2D* hist_px_py;
        TH2D* hist_py_pz;
        TH2D* hist_pz_px;

        TH2D* hist_beta_mom_global;
        TH2D* hist_mom_dedx_mdc_global;

        std::vector<ILH::Event> event_buffer[CENTRALITY_CLASSES_NUMBER][PLATES_NUMBER];

        
        //---------------------- single particle histograms ------------------------------

        TH1D* hist_single_px;
        TH1D* hist_single_py;
        TH1D* hist_single_pz;
        TH1D* hist_single_E;


        //cuts on beta momentum
        TCutG * m_cutPBetaProtonToFbetaMom;
        TCutG * m_cutPBetaProtonRPCbetaMom;
        TCutG * m_cutPBetaDeuteronToFbetaMom;
        TCutG * m_cutPBetaDeuteronRPCbetaMom;
        TCutG * m_cutPBetaDeuteronToFdEdx;
        TCutG * m_cutPBetaDeuteronRPCdEdx;

        TH2D* cut_hist_dphi_dtheta_deuteron;
        TH2D* cut_hist_dphi_dtheta_proton;
        TH2D* cut_hist_dphi_dtheta_proton_deuteron;

        void CreateHistograms();
        void SaveHistograms(TString outFileName);

        void FillSignal(Event& ev, int cent);
        void MixAndClearAllPlatesCent();


        Analysis() {
            m_RNG = new TRandom();
            this->CreateHistograms();
        }
        ~Analysis() {}
    };

}

#endif
