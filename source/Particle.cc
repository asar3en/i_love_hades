#include "Particle.h"

ILH::ParticleDiff ILH::Particle::GetParticleDifference(const Particle& a,const Particle& b)
{
    ILH::ParticleDiff diff;
    diff.deltaPhi1 = fmod(a.phi1 - b.phi1, 360);
    diff.deltaPhi2 = fmod(a.phi2 - b.phi2, 360);

    diff.deltaTheta1 = fmod(a.theta1 - b.theta1, 360);
    diff.deltaTheta2 = fmod(a.theta2 - b.theta2, 360);

    const Double_t tPx = a.momentumVector.Px() + b.momentumVector.Px();
    const Double_t tPy = a.momentumVector.Py() + b.momentumVector.Py();
    const Double_t tPz = a.momentumVector.Pz() + b.momentumVector.Pz();
    const Double_t tE  = a.momentumVector.E()  + b.momentumVector.E();

    const Double_t tPt = tPx * tPx + tPy * tPy;
    const Double_t tMt = tE  * tE  - tPz * tPz;//mCVK

    const Double_t mt = TMath::Sqrt(tMt);
    const Double_t Kt  = TMath::Sqrt(tPt); //MeV
    const Double_t Kt_G = Kt/1000;//GeV

    const Double_t tBeta = tPz / tE;
    const Double_t tGamma = tE/ tMt;

    //transform to LCMS
    const Double_t particle1lcms_pz = tGamma * (a.momentumVector.Pz() - tBeta * a.momentumVector.E());
    const Double_t particle1lcms_e  = tGamma * (a.momentumVector.E()  - tBeta * a.momentumVector.Pz());
    const Double_t particle2lcms_pz = tGamma * (b.momentumVector.Pz() - tBeta * b.momentumVector.E());
    const Double_t particle2lcms_e  = tGamma * (b.momentumVector.E()  - tBeta * b.momentumVector.Pz());

    //rotate in transverse plane
    const Double_t particle1lcms_px = ( a.momentumVector.Px() * tPx + a.momentumVector.Py() * tPy) / Kt;
    const Double_t particle1lcms_py = (-a.momentumVector.Px() * tPy + a.momentumVector.Py() * tPx) / Kt;
    const Double_t particle2lcms_px = ( b.momentumVector.Px() * tPx + b.momentumVector.Py() * tPy) / Kt;
    const Double_t particle2lcms_py = (-b.momentumVector.Px() * tPy + b.momentumVector.Py() * tPx) / Kt;

    const Double_t QOut  = TMath::Abs(particle1lcms_px - particle2lcms_px);
    const Double_t QSide = TMath::Abs(particle1lcms_py - particle2lcms_py);
    const Double_t QLong = TMath::Abs(particle1lcms_pz - particle2lcms_pz);

    const Double_t mDE = particle1lcms_e - particle2lcms_e;
    const Double_t QInv = TMath::Sqrt(TMath::Abs(QOut * QOut + QSide * QSide + QLong * QLong - mDE * mDE));

    diff.qInv = QInv;

    return diff;
}

std::array<std::pair<std::vector<int>, std::vector<int>>, 24> 
        ILH::Particle::m_CreatePairLayers(const std::array<std::vector<int>, 24>  &track1, const std::array<std::vector<int>, 24>  &track2)
{
    std::array<std::pair<std::vector<int>, std::vector<int>>, 24>  pairLayers;
    std::transform(track1.begin(), track1.end(), track2.begin(), pairLayers.begin(),
        [](const auto &layer1,const auto &layer2){return std::make_pair(layer1,layer2);});

    return pairLayers;
}

std::array<int, 24> ILH::Particle::GetWireDistances(const Particle& a, const Particle& b) {
    std::array<std::pair<std::vector<int>, std::vector<int>>, 24> pairs = ILH::Particle::m_CreatePairLayers(a.wires, b.wires);

    std::array<int, 24> layerDistances;

    auto unOp = [](const std::pair<std::vector<int>, std::vector<int>> &layer) -> int {
            if(layer.first.size() > 0 && layer.second.size() > 0) {
                long minDistance = std::numeric_limits<int>::max();

                for(const auto& wire1: layer.first)
                    for(const auto& wire2: layer.second)
                        minDistance = std::min(minDistance, std::abs(static_cast<long>(wire1) - static_cast<long>(wire2)));
                return minDistance;
            } 
            else 
                return -1;
        };

    std::transform(pairs.begin(), pairs.end(), layerDistances.begin(), unOp);

    return layerDistances;
}
