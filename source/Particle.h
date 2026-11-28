#ifndef _PARTICLE_H_
#define _PARTICLE_H_
#include "hydraRootIncludes.h"



namespace ILH {
    //in hades depending on the exit angle we either hit TOF at large angles or RPC at smaller ones
    enum ToFDetectorType {RPC = 0, TOF = 1}; 
    enum ParticleType {PROTON = 0, DEUTERON = 1};

    struct ParticleDiff {
        Double_t deltaPhi1, deltaPhi2;
        Double_t deltaTheta1, deltaTheta2;
        Double_t kstar;
        Double_t kstar_kine;
        std::array<int, 24>  wires;
    };

    class Particle {
    private:
        static std::array<std::pair<std::vector<int>, std::vector<int>>, 24>
            m_CreatePairLayers(const std::array<std::vector<int>, 24>  &track1, const std::array<std::vector<int>, 24>  &track2);

    public:
        Double_t mom;
        Double_t beta;

        Double_t phi1, phi2;

        Double_t theta1, theta2;

        ToFDetectorType tofType;

        TLorentzVector momentumVector;
        TLorentzVector kineMomentumVector;

        ILH::ParticleType pType;

        Double_t rapidity;
        Double_t chi2;
        Double_t R;
        Double_t Z;

        bool isAccuratePerSim = false;

        std::array<std::vector<int>, 24>  wires; //mdc wires hit info from hparticlemetamather

        Particle() {}

        Particle(Double_t m, Double_t p1, Double_t p2, Double_t t1, Double_t t2, ToFDetectorType t,
                    TLorentzVector momV, Double_t chi, Double_t r, Double_t z): mom(m), phi1(p1), phi2(p2), theta1(t1), theta2(t2), tofType(t),
                    momentumVector(momV), R(r), Z(z) {}

        Particle(HParticle* part, ParticleType type);

        ~Particle() {}
        
        
        static double GetkT(Particle *p1, Particle *p2){
            TLorentzVector mom1 = p1->momentumVector;
            TLorentzVector mom2 = p2->momentumVector;
            double kT =  0.5* TMath::Sqrt((mom1.Px()+mom2.Px())*(mom1.Px()+mom2.Px())+(mom1.Py()+mom2.Py())*(mom1.Py()+mom2.Py()));
            return kT;
        }

        //does not calculate wire differences
        [[nodiscard]] static ParticleDiff GetParticleDifference(const Particle& a, const Particle& b);

        [[nodiscard]] static std::array<int, 24> GetWireDistances(const Particle& a, const Particle& b);
    };
}

#endif
