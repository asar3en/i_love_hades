#include "Particle.h"
#include "Configuration.h"
#include "TLorentzVector.h"

ILH::Particle::Particle(HParticle *part, ParticleType type)
{
    this->mom            = part->getMomentum();
    this->beta           = part->getBeta();
    this->phi1           = part->getPhi();
    this->phi2           = part->getPhi2();
    this->theta1         = part->getTheta();
    this->theta2         = part->getTheta2();
    this->R              = part->getR();
    this->Z              = part->getZ();
    this->tofType        = (part->getSystemUsed() == 0) ? ILH::ToFDetectorType::RPC : ILH::ToFDetectorType::TOF;
    this->chi2           = part->getChi2();
    this->rapidity       = part->Rapidity();

    if(type == PROTON)
        part -> calc4vectorProperties(HPhysicsConstants::mass(14)); //14 - proton, 45 - deuteron
    else if(type == DEUTERON)
        part -> calc4vectorProperties(HPhysicsConstants::mass(45)); //14 - proton, 45 - deuteron

    TLorentzVector tl(part->Px(), part->Py(), part->Pz(), part->E());

    this->momentumVector = tl;

    this->pType = type;
}

ILH::ParticleDiff ILH::Particle::GetParticleDifference(const Particle &a, const Particle &b)
{
    ILH::ParticleDiff diff;
    diff.deltaPhi1 = fmod(a.phi1 - b.phi1, 360);
    diff.deltaPhi2 = fmod(a.phi2 - b.phi2, 360);

    diff.deltaTheta1 = fmod(a.theta1 - b.theta1, 360);
    diff.deltaTheta2 = fmod(a.theta2 - b.theta2, 360);

    std::function<Double_t(const TLorentzVector&, const TLorentzVector&)> calc_kstar = [](const TLorentzVector& tlv1, const TLorentzVector& tlv2) {
        Double_t tPx = tlv1.Px() + tlv2.Px();
        Double_t tPy = tlv1.Py() + tlv2.Py();
        Double_t tPz = tlv1.Pz() + tlv2.Pz();
        Double_t tE  = tlv1.E()  + tlv2.E();
        Double_t tPt = tPx * tPx + tPy * tPy;
        Double_t tMt = tE * tE - tPz * tPz;  // mCVK;
        Double_t tM  = TMath::Sqrt(tMt - tPt);
        tMt = TMath::Sqrt(tMt);
        tPt = TMath::Sqrt(tPt);

        // Boost to LCMS
        Double_t tBeta  = tPz / tE;
        Double_t tGamma = tE / tMt;
        Double_t fZ     = tGamma * (tlv1.Pz() - tBeta * tlv1.E());
        Double_t tE1L   = tGamma * (tlv1.E() - tBeta * tlv1.Pz());

        // Transform to LCMS
        // Rotate in transverse plane
        Double_t fX = (tlv1.Px() * tPx + tlv1.Py() * tPy) / tPt;
        Double_t fY = (-tlv1.Px() * tPy + tlv1.Py() * tPx) / tPt;

        // Boost to pair cms
        fX = tMt / tM * (fX - tPt / tMt * tE1L);
        Double_t fT = TMath::Sqrt(TMath::Abs(fY * fY + fX * fX + fZ * fZ));

        return fT;
    };

    diff.kstar = calc_kstar(a.momentumVector, b.momentumVector);
    if(USE_KINE > 0)
        diff.kstar_kine = calc_kstar(a.kineMomentumVector, b.kineMomentumVector);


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
