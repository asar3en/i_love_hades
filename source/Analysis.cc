#include "Analysis.h"

void ILH::Analysis::m_InsertIntoHist(ILH::Particle a, ILH::Particle b, int pType, int cent, int sigOrBG) {
    if(a.tofType != b.tofType)
        return;

    ILH::Particle A,B;

    //this helps with some weird shapes in histograms
    if(m_RNG->Uniform() > 0.5) {
            A = a;
            B = b;
    } else {
        A = b;
        B = a;
    }

    ParticleDiff diff = ILH::Particle::GetParticleDifference(A,B);
    diff.wires = ILH::Particle::GetWireDistances(A,B);

    int min_distance = 1e6;
    for (const auto &dist : diff.wires)
    if (dist != -1)
        if (dist < min_distance) {
            min_distance = dist;
        }

    auto checkIfEvenOneUnderCuttoff = [diff](float cutoff) -> bool {
        for (const auto &dist : diff.wires)
            if (dist != -1)
                if (dist < cutoff) 
                    return true;

        return false;
    };

    std::vector<int> flags;

    //HERE PUT ALL THE DIFFERENT FLAGS THAT YOU WANT TO LOOK AT
    if(true) flags.push_back(0);
    if(abs(diff.deltaPhi1) > 1 || abs(diff.deltaTheta1) > 1) flags.push_back(1);
    if(abs(diff.deltaPhi1) > 2 || abs(diff.deltaTheta1) > 2) flags.push_back(2);
    if(abs(diff.deltaPhi1) > 3 || abs(diff.deltaTheta1) > 3) flags.push_back(3);
    if(abs(diff.deltaPhi1) > 4 || abs(diff.deltaTheta1) > 4) flags.push_back(4);
    if(abs(diff.deltaPhi1) > 5 || abs(diff.deltaTheta1) > 5) flags.push_back(5);

    if(checkIfEvenOneUnderCuttoff(1)) flags.push_back(6);
    if(checkIfEvenOneUnderCuttoff(2)) flags.push_back(7);
    if(checkIfEvenOneUnderCuttoff(3)) flags.push_back(8);
    if(checkIfEvenOneUnderCuttoff(4)) flags.push_back(9);

    if(checkIfEvenOneUnderCuttoff(1) && (abs(diff.deltaPhi1) > 2 || abs(diff.deltaTheta1) > 2))  flags.push_back(10);
    if(checkIfEvenOneUnderCuttoff(2) && (abs(diff.deltaPhi1) > 2 || abs(diff.deltaTheta1) > 2))  flags.push_back(11);
    if(checkIfEvenOneUnderCuttoff(3) && (abs(diff.deltaPhi1) > 2 || abs(diff.deltaTheta1) > 2))  flags.push_back(12);
    if(checkIfEvenOneUnderCuttoff(4) && (abs(diff.deltaPhi1) > 2 || abs(diff.deltaTheta1) > 2))  flags.push_back(13);
    
    if(checkIfEvenOneUnderCuttoff(1) && (abs(diff.deltaPhi1) > 3 || abs(diff.deltaTheta1) > 3))  flags.push_back(14);
    if(checkIfEvenOneUnderCuttoff(2) && (abs(diff.deltaPhi1) > 3 || abs(diff.deltaTheta1) > 3))  flags.push_back(15);
    if(checkIfEvenOneUnderCuttoff(3) && (abs(diff.deltaPhi1) > 3 || abs(diff.deltaTheta1) > 3))  flags.push_back(16);
    if(checkIfEvenOneUnderCuttoff(4) && (abs(diff.deltaPhi1) > 3 || abs(diff.deltaTheta1) > 3))  flags.push_back(17);
    
    hist_qinv_wires[sigOrBG]->Fill(diff.qInv, min_distance);

    for(int f : flags) {
        hist_flagFill[sigOrBG]->Fill(diff.qInv, f);

        hist_histQinv                   [f][pType][cent][sigOrBG]->Fill(diff.qInv);

        hist_deltaPhi1_deltaTheta1_qinv [f][pType][cent][sigOrBG]->Fill(diff.qInv, diff.deltaPhi1, diff.deltaTheta1);
        hist_deltaPhi2_deltaTheta2_qinv [f][pType][cent][sigOrBG]->Fill(diff.qInv, diff.deltaPhi2, diff.deltaTheta2);
        hist_chi22_chi12_qinv           [f][pType][cent][sigOrBG]->Fill(diff.qInv, (A.chi2*B.chi2));
        hist_deltaR_qinv                [f][pType][cent][sigOrBG]->Fill(diff.qInv, (A.R - B.R));
        hist_deltaZ_qinv                [f][pType][cent][sigOrBG]->Fill(diff.qInv, (A.Z - B.Z));

        hist_dphi_dtheta                [f][pType][cent][sigOrBG]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom                   [f][pType][cent][sigOrBG]->Fill(A.mom, A.beta);
        hist_beta_mom                   [f][pType][cent][sigOrBG]->Fill(B.mom, B.beta);
    }
}

void ILH::Analysis::CreateHistograms() {
    this->hist_flagFill[SIG] = new TH2D("flagFill", "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);
    this->hist_flagFill[BG] =  new TH2D("flagFillBG", "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);
    this->hist_qinv_wires[SIG] = new TH2D("qinv_wires_sig", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);
    this->hist_qinv_wires[BG] = new TH2D("qinv_wires_bg", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);


    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
        for(int part = 0; part < PARTICLE_TYPES_NUMBER; part++)
            for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++)
                for(int sigOrBG = 0; sigOrBG < 2; sigOrBG++) {
        this->hist_deltaPhi1_deltaTheta1_qinv  [flag][part][cent][sigOrBG] = new TH3D("dphi1_dtheta1_qinv", "Q_{inv} vs \\Delta \\phi_1 vs \\Delta_theta_1",100,0,3000, 50, -360, 360, 50,-100,100);
        this->hist_deltaPhi2_deltaTheta2_qinv  [flag][part][cent][sigOrBG] = new TH3D("dphi2_dtheta2_qinv", "Q_{inv} vs \\Delta \\phi_2 vs \\Delta_theta_2",100,0,3000,  50, -360, 360, 50,-100,100);
        this->hist_chi22_chi12_qinv            [flag][part][cent][sigOrBG] = new TH2D("chi2_times_chi2_qinv", "Q_{inv} vs\\chi_2^2 * \\chi_2^2",100,0,3000, 100, 0, 100);
        this->hist_deltaR_qinv                 [flag][part][cent][sigOrBG] = new TH2D("dR_qinv", "Q_{inv} vs\\Delta R",100,0,3000, 100, -150, 150);
        this->hist_deltaZ_qinv                 [flag][part][cent][sigOrBG] = new TH2D("dZ_qinv", "Q_{inv} vs \\Delta R",100,0,3000, 100, -150, 150);

        this->hist_histQinv     [flag][part][cent][sigOrBG] = new TH1D("qinv_pair_signal", "Pair Qinv Signal", 1000, 0, 1000);
        this->hist_wireDistance [flag][part][cent][sigOrBG] = new TH1D("wire_distances", "Wire Distances", 16, -1.5, 14.5);              
        this->hist_dphi_dtheta  [flag][part][cent][sigOrBG] = new TH2D("dphi_dtheta", "DPhi vs DTheta",360,-360, 360, 360, -360, 360);
        this->hist_beta_mom     [flag][part][cent][sigOrBG] = new TH2D("beta_mom", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    }
}

void ILH::Analysis::SaveHistograms(TString outFileName) {
    TFile* outFile = new TFile(outFileName, "RECREATE");

    this->hist_flagFill[SIG]->Write();
    this->hist_flagFill[BG]->Write();

    this->hist_qinv_wires[SIG]->Write();
    this->hist_qinv_wires[BG]->Write();

    TH2D* aha = (TH2D*) this->hist_flagFill[SIG]->Clone("flagFillDivided");
    aha->Divide(this->hist_flagFill[BG]);
    aha->Write();

     const char* particleNames[3] = {"Protons", "Deuterons", "Protons-Deuterons"};

    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
        for(int part = 0; part < PARTICLE_TYPES_NUMBER; part++)
            for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++)
                for(int sigOrBG = 0; sigOrBG < 2; sigOrBG++) {


        TString nameSig = TString::Format("%d_%s_cent_%d____%d", flag, particleNames[part], cent, sigOrBG);
        TDirectory* dirCent = outFile->mkdir(nameSig);
        dirCent->cd();

        this->hist_deltaPhi1_deltaTheta1_qinv  [flag][part][cent][sigOrBG]->Write();
        this->hist_deltaPhi2_deltaTheta2_qinv  [flag][part][cent][sigOrBG]->Write();
        this->hist_chi22_chi12_qinv            [flag][part][cent][sigOrBG]->Write();
        this->hist_deltaR_qinv                 [flag][part][cent][sigOrBG]->Write();
        this->hist_deltaZ_qinv                 [flag][part][cent][sigOrBG]->Write();

        this->hist_histQinv     [flag][part][cent][sigOrBG]->Write();
        this->hist_wireDistance [flag][part][cent][sigOrBG]->Write();       
        this->hist_dphi_dtheta  [flag][part][cent][sigOrBG]->Write();           
        this->hist_beta_mom     [flag][part][cent][sigOrBG]->Write();      
    }

    outFile->Close();
}

void ILH::Analysis::FillSignal(Event &ev, int pType, int cent) {
    for(int i = 0; i < ev.particles.size(); i++) 
        for(int j = i+1; j < ev.particles.size(); j++)
            this->m_InsertIntoHist(ev.particles[i], ev.particles[j], pType, cent, SIG);
}

//make it more readable sometime later
void ILH::Analysis::Mixing(int pType, int cent, int plate) {

    for(int i = 0; i < event_buffer[pType][cent][plate].size(); i++) 
        for(int a = 0; a < event_buffer[pType][cent][plate][i].particles.size(); a++) 
            for(int j = i+1; j < event_buffer[pType][cent][plate].size(); j++) 
                for(int b = 0; b < event_buffer[pType][cent][plate][j].particles.size(); b++) 
                    this->m_InsertIntoHist(event_buffer[pType][cent][plate][i].particles[a], 
                        event_buffer[pType][cent][plate][j].particles[b], pType, cent, BG);
      
}
