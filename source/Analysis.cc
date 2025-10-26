#include "Analysis.h"

void ILH::Analysis::m_InsertIntoHist(ILH::Particle a, ILH::Particle b, int cent, int sigOrBG) {
    ILH::Particle A,B;

    if(a.tofType != b.tofType)
        return;

    //this helps with some weird shapes in histograms
    if(m_RNG->Uniform() > 0.5) {
            A = a;
            B = b;
    } else {
        A = b;
        B = a;
    }

    ParticleDiff diff = ILH::Particle::GetParticleDifference(A,B);
    //diff.wires = ILH::Particle::GetWireDistances(A,B);

    Long64_t flags = 0b0;

    bool lowRapidity =  (abs(A.rapidity) < 0.7) && (abs(B.rapidity) < 0.7);

    //HERE PUT ALL THE DIFFERENT FLAGS THAT YOU WANT TO LOOK AT

    std::function<bool(double, double)> openingAngleCond = [A,B](double phi, double theta) {
        if(((TMath::Abs(A.theta1 - B.theta1) < theta) && (TMath::Abs(A.phi1-B.phi1) < phi)))
            return false;
        else return true;
    };


    if(true)   flags |= (1 << 0); //default all goes flag

    //start at phi = 1,2 theta = 1-12
    if(openingAngleCond(16,1)) {flags |= (1 << 1); }
    if(openingAngleCond(16,2)) {flags |= (1 << 2); }
    if(openingAngleCond(16,3)) {flags |= (1 << 3); }
    if(openingAngleCond(16,4)) {flags |= (1 << 4); }
    if(openingAngleCond(16,5)) {flags |= (1 << 5); }
    if(openingAngleCond(16,6)) {flags |= (1 << 6); }
    if(openingAngleCond(16,7)) {flags |= (1 << 7); }
    if(openingAngleCond(16,8)) {flags |= (1 << 8); }
    if(openingAngleCond(16,9)) {flags |= (1 << 9); }
    if(openingAngleCond(16,10)) {flags |= (1 << 10); }
    if(openingAngleCond(16,11)) {flags |= (1 << 11); }
    if(openingAngleCond(16,12)) {flags |= (1 << 12); }



    if(sigOrBG == 0)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill[cent]->Fill(diff.qInv, i);

        hist_histQinv                   [i][cent]->Fill(diff.qInv);

        hist_deltaPhi1_deltaTheta1_qinv [i][cent]->Fill(diff.qInv, diff.deltaPhi1, diff.deltaTheta1);
        hist_deltaPhi2_deltaTheta2_qinv [i][cent]->Fill(diff.qInv, diff.deltaPhi2, diff.deltaTheta2);
        hist_chi22_chi12_qinv           [i][cent]->Fill(diff.qInv, (A.chi2*B.chi2));
        hist_deltaR_qinv                [i][cent]->Fill(diff.qInv, (A.R - B.R));
        hist_deltaZ_qinv                [i][cent]->Fill(diff.qInv, (A.Z - B.Z));

        hist_dphi_dtheta                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom                   [i][cent]->Fill(B.mom, B.beta);
    }

    else if(sigOrBG == 1)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill_BG[cent]->Fill(diff.qInv, i);

        hist_histQinv_BG                   [i][cent]->Fill(diff.qInv);
        
        hist_deltaPhi1_deltaTheta1_qinv_BG [i][cent]->Fill(diff.qInv, diff.deltaPhi1, diff.deltaTheta1);
        hist_deltaPhi2_deltaTheta2_qinv_BG [i][cent]->Fill(diff.qInv, diff.deltaPhi2, diff.deltaTheta2);
        hist_chi22_chi12_qinv_BG           [i][cent]->Fill(diff.qInv, (A.chi2*B.chi2));
        hist_deltaR_qinv_BG                [i][cent]->Fill(diff.qInv, (A.R - B.R));
        hist_deltaZ_qinv_BG                [i][cent]->Fill(diff.qInv, (A.Z - B.Z));

        hist_dphi_dtheta_BG                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom_BG                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom_BG                   [i][cent]->Fill(B.mom, B.beta);
    }
}

void ILH::Analysis::CreateHistograms() {
    const char* particleNames[3] = {"Protons", "Deuterons", "Protons-Deuterons"};

    for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        TString nameSig = TString::Format("%s_flagFill_%d", particleNames[TARGET_PARTICLE], cent);
        this->hist_flagFill[cent] = new TH2D(nameSig, "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);

        TString nameSigBG = TString::Format("%s_flagFill_%d_BG", particleNames[TARGET_PARTICLE], cent);
        this->hist_flagFill_BG[cent] =  new TH2D(nameSigBG, "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);
    }

    this->hist_qinv_wires = new TH2D("qinv_wires_sig", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);
    this->hist_qinv_wires_BG = new TH2D("qinv_wires_bg", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);

    this->hist_beta_mom_global = new TH2D("beta_mom_global", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    this->hist_mom_dedx_mdc_global = new TH2D("dedx_mdc_global", "mdc dedx(momentum)",1000,0, 3000, 1000, 0, 200);
    this->hist_mom_dedx_mdc_global_deuterons = new TH2D("dedx_mdc_deuterons", "mdc dedx(momentum) deuterons",1000,0, 3000, 1000, 0, 200);

    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
            for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        
        this->hist_deltaPhi1_deltaTheta1_qinv  [flag][cent] = new TH3D("dphi1_dtheta1_qinv", "Q_{inv} vs \\Delta \\phi_1 vs \\Delta_theta_1",100,0,3000, 50, -360, 360, 50,-100,100);
        this->hist_deltaPhi2_deltaTheta2_qinv  [flag][cent] = new TH3D("dphi2_dtheta2_qinv", "Q_{inv} vs \\Delta \\phi_2 vs \\Delta_theta_2",100,0,3000,  50, -360, 360, 50,-100,100);
        this->hist_dphi_dtheta                 [flag][cent] = new TH2D("dphi_dtheta", "DPhi vs DTheta",720,-360, 360, 720, -360, 360);
        this->hist_chi22_chi12_qinv            [flag][cent] = new TH2D("chi2_times_chi2_qinv", "Q_{inv} vs\\chi_2^2 * \\chi_2^2",100,0,3000, 100, 0, 100);
        this->hist_deltaR_qinv                 [flag][cent] = new TH2D("dR_qinv", "Q_{inv} vs\\Delta R",100,0,3000, 100, -150, 150);
        this->hist_deltaZ_qinv                 [flag][cent] = new TH2D("dZ_qinv", "Q_{inv} vs \\Delta R",100,0,3000, 100, -150, 150);
        this->hist_beta_mom     [flag][cent] = new TH2D("beta_mom", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    
        this->hist_histQinv     [flag][cent] = new TH1D("qinv_pair_signal", "Pair Qinv Signal", 1000, 0, 1000);

    
        this->hist_deltaPhi1_deltaTheta1_qinv_BG  [flag][cent] = new TH3D("dphi1_dtheta1_qinv_BG", "Q_{inv} vs \\Delta \\phi_1 vs \\Delta_theta_1",100,0,3000, 50, -360, 360, 50,-100,100);
        this->hist_deltaPhi2_deltaTheta2_qinv_BG  [flag][cent] = new TH3D("dphi2_dtheta2_qinv_BG", "Q_{inv} vs \\Delta \\phi_2 vs \\Delta_theta_2",100,0,3000,  50, -360, 360, 50,-100,100);
        this->hist_dphi_dtheta_BG                 [flag][cent] = new TH2D("dphi_dtheta_BG", "DPhi vs DTheta",720,-360, 360, 720, -360, 360);
        this->hist_chi22_chi12_qinv_BG            [flag][cent] = new TH2D("chi2_times_chi2_qinv_BG", "Q_{inv} vs\\chi_2^2 * \\chi_2^2",100,0,3000, 100, 0, 100);
        this->hist_deltaR_qinv_BG                 [flag][cent] = new TH2D("dR_qinv_BG", "Q_{inv} vs\\Delta R",100,0,3000, 100, -150, 150);
        this->hist_deltaZ_qinv_BG                 [flag][cent] = new TH2D("dZ_qinv_BG", "Q_{inv} vs \\Delta R",100,0,3000, 100, -150, 150);
        this->hist_beta_mom_BG                    [flag][cent] = new TH2D("beta_mom_BG", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    
        this->hist_histQinv_BG  [flag][cent] = new TH1D("qinv_pair_signal_BG", "Pair Qinv Signal", 1000, 0, 1000);

        this->hist_wireDistance [flag][cent] = new TH1D("wire_distances_BG", "Wire Distances", 16, -1.5, 14.5);              
        
    }
}

void ILH::Analysis::SaveHistograms(TString outFileName) {
    TFile* outFile = new TFile(outFileName, "RECREATE");
    const char* particleNames[3] = {"Protons", "Deuterons", "Protons-Deuterons"};

    this->hist_beta_mom_global->Write();
    hist_mom_dedx_mdc_global->Write();
    hist_mom_dedx_mdc_global_deuterons->Write();

    for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        this->hist_flagFill[cent]->Write();
        this->hist_flagFill_BG[cent]->Write();

        TString nameSig = TString::Format("%s_flagFill_divided_%d", particleNames[TARGET_PARTICLE], cent);
        TH2D* aha = (TH2D*) this->hist_flagFill[cent]->Clone(nameSig);
        aha->Divide(this->hist_flagFill_BG[cent]);
        aha->Write();
    }

    this->hist_qinv_wires->Write();
    this->hist_qinv_wires_BG->Write();

    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
        for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {

        TString nameSig = TString::Format("%d_%s_cent_%d", flag, particleNames[TARGET_PARTICLE], cent);
        TDirectory* dirCent = outFile->mkdir(nameSig);
        dirCent->cd();

        this->hist_deltaPhi1_deltaTheta1_qinv  [flag][cent]->Write();
        this->hist_deltaPhi2_deltaTheta2_qinv  [flag][cent]->Write();
        this->hist_dphi_dtheta                 [flag][cent]->Write();
        this->hist_chi22_chi12_qinv            [flag][cent]->Write();
        this->hist_deltaR_qinv                 [flag][cent]->Write();
        this->hist_deltaZ_qinv                 [flag][cent]->Write();
        this->hist_beta_mom     [flag][cent]->Write();
    
        this->hist_histQinv     [flag][cent]->Write();

    
        this->hist_deltaPhi1_deltaTheta1_qinv_BG  [flag][cent]->Write();
        this->hist_deltaPhi2_deltaTheta2_qinv_BG  [flag][cent]->Write();
        this->hist_dphi_dtheta_BG                 [flag][cent]->Write();
        this->hist_chi22_chi12_qinv_BG            [flag][cent]->Write();
        this->hist_deltaR_qinv_BG                 [flag][cent]->Write();
        this->hist_deltaZ_qinv_BG                 [flag][cent]->Write();
        this->hist_beta_mom_BG                    [flag][cent]->Write();
    
        this->hist_histQinv_BG  [flag][cent]->Write();

        //this->hist_wireDistance [flag][cent]->Write();

    }

    outFile->Close();
}

void ILH::Analysis::FillSignal(Event &ev, int cent) {
    for(int i = 0; i < ev.particles.size(); i++) 
        for(int j = i+1; j < ev.particles.size(); j++)
            if(m_MixingParticleCheck(ev.particles[i], ev.particles[j]))
                this->m_InsertIntoHist(ev.particles[i], ev.particles[j], cent, SIG);
}

//make it more readable sometime later
void ILH::Analysis::Mixing(int cent, int plate) {
    for(int i = 0; i < event_buffer[cent][plate].size(); i++) 
        for(int a = 0; a < event_buffer[cent][plate][i].particles.size(); a++) 
            for(int j = i+1; j < event_buffer[cent][plate].size(); j++) 
                for(int b = 0; b < event_buffer[cent][plate][j].particles.size(); b++) 
                    if(m_MixingParticleCheck(event_buffer[cent][plate][i].particles[a],
                        event_buffer[cent][plate][j].particles[b]))
                    this->m_InsertIntoHist(event_buffer[cent][plate][i].particles[a], 
                        event_buffer[cent][plate][j].particles[b], cent, BG);
}

bool ILH::Analysis::m_MixingParticleCheck(ILH::Particle &a, ILH::Particle &b) {
    bool mixingCondition;
    if(PARTICLE_TYPES_NUMBER == 0)
        mixingCondition = (a.pType == ILH::ParticleType::PROTON) &&
            (b.pType == ILH::ParticleType::PROTON);

    else if(PARTICLE_TYPES_NUMBER == 1)
        mixingCondition = (a.pType == ILH::ParticleType::DEUTERON) &&
            (b.pType == ILH::ParticleType::DEUTERON);

    else if(PARTICLE_TYPES_NUMBER == 2) 
        mixingCondition = !(a.pType == b.pType);

    return mixingCondition;
}
