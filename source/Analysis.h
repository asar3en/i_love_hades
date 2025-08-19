#ifndef _ANALYSIS_
#define _ANALYSIS_
#include "Particle.h"

#define PARTICLE_TYPES_NUMBER 1
#define CENTRALITY_CLASSES_NUMBER 3 //1 - 0-40 centralities into same array, anything more than 1 is described in constructor
#define PLATES_NUMBER 15 //always stays 15
#define FLAGS_NUMBER 4 //number of individual flags that will be analyzed

#define SIG 0
#define BG 1

namespace ILH {

    struct Event {
        Long64_t eventID;

        std::vector<ILH::Particle> particles;

        Int_t centrality;
        Int_t plate;
    };

    class Analysis{

        //analysis histograms
        TH2D* hist_flagFill[PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_flagFill_BG[PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH3D* hist_deltaPhi1_deltaTheta1_qinv       [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH3D* hist_deltaPhi2_deltaTheta2_qinv       [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_dphi_dtheta                      [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_chi22_chi12_qinv                 [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_deltaR_qinv                      [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_deltaZ_qinv                      [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_beta_mom                         [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH1D* hist_histQinv                         [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_correlationFunction              [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH3D* hist_deltaPhi1_deltaTheta1_qinv_BG    [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH3D* hist_deltaPhi2_deltaTheta2_qinv_BG    [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_dphi_dtheta_BG                   [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_chi22_chi12_qinv_BG              [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_deltaR_qinv_BG                   [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_deltaZ_qinv_BG                   [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH2D* hist_beta_mom_BG                      [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TH1D* hist_histQinv_BG                      [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_correlationFunction_BG           [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        //mdc wire stuff
        TH2D* hist_qinv_wires;
        TH2D* hist_qinv_wires_BG;
        TH1D* hist_wireDistance                  [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];
        TH1D* hist_wireDistance_BG               [FLAGS_NUMBER][PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER];

        TRandom* m_RNG;

        void m_InsertIntoHist(ILH::Particle a, ILH::Particle b, int pType, int cent, int sigOrBG);

    public:
        TH2D* hist_beta_mom_global;

        std::vector<ILH::Event> event_buffer[PARTICLE_TYPES_NUMBER][CENTRALITY_CLASSES_NUMBER][PLATES_NUMBER];

        //cuts on beta momentum
        TCutG * m_cutPBetaProtonToF;
        TCutG * m_cutPBetaProtonRPC;
        TCutG * m_cutPBetaDeuteronToF;
        TCutG * m_cutPBetaDeuteronRPC;

        void CreateHistograms();
        void SaveHistograms(TString outFileName);

        void FillSignal(Event& ev, int pType, int cent);

        void Mixing(int pType, int cent, int plate);

        Analysis() {
            m_RNG = new TRandom();
            this->CreateHistograms();
        }
        ~Analysis() {}
    };

}

#endif