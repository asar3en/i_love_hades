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
    diff.wires = ILH::Particle::GetWireDistances(A,B);

    Long64_t flags = 0b0;

    //HERE PUT ALL THE DIFFERENT FLAGS THAT YOU WANT TO LOOK AT

    std::function<bool(double, double)> openingAngleCond = [A,B](double phi, double theta) -> bool {
        if(((TMath::Abs(A.theta1 - B.theta1) < theta) && (TMath::Abs(A.phi1-B.phi1) < phi)))
            return false;
        else return true;
    };
/*
    std::function<bool(float)> checkIfOneWirePairIsUnderCutoff = [diff](float cutoff) -> bool {
        for(const auto &dist: diff.wires) 
            if(dist != -1)
                if(dist < cutoff)
                    return true;
        return false;
    };
*/
    double kT = ILH::Particle::GetkT(&A,&B);

    if(true)   flags |= (1 << 0); //default all goes flag
    if(openingAngleCond(16, 7)) flags |= (1 << 1);
    if(openingAngleCond(16, 9)) flags |= (1 << 2);
    if(openingAngleCond(16, 6)) flags |= (1 << 3);
    if(openingAngleCond(14, 7)) flags |= (1 << 4);
    if(openingAngleCond(16, 8)) flags |= (1 << 5);
    if(A.isAccuratePerSim && B.isAccuratePerSim) flags |= (1 << 6);

    hist_pair_count_total->Fill(diff.kstar);
    if(A.isAccuratePerSim && B.isAccuratePerSim)
        hist_pairs_count_confirmed->Fill(diff.kstar);

    if(sigOrBG == 0)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill[cent]->Fill(diff.kstar, i);

        hist_Signal                     [i][cent]->Fill(diff.kstar);

        hist_deltaPhi1_deltaTheta1_kstar [i][cent]->Fill(diff.kstar, diff.deltaPhi1, diff.deltaTheta1);
        hist_deltaPhi2_deltaTheta2_kstar [i][cent]->Fill(diff.kstar, diff.deltaPhi2, diff.deltaTheta2);
        hist_chi22_chi12_kstar           [i][cent]->Fill(diff.kstar, (A.chi2*B.chi2));
        hist_deltaR_kstar                [i][cent]->Fill(diff.kstar, (A.R - B.R));
        hist_deltaZ_kstar                [i][cent]->Fill(diff.kstar, (A.Z - B.Z));
        hist_kt_kstar     [i][cent]->Fill(kT, diff.kstar);

        hist_dphi_dtheta                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom                   [i][cent]->Fill(B.mom, B.beta);
    }

    else if(sigOrBG == 1)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill_BG[cent]->Fill(diff.kstar, i);

        hist_Background                    [i][cent]->Fill(diff.kstar);
        
        hist_deltaPhi1_deltaTheta1_kstar_BG [i][cent]->Fill(diff.kstar, diff.deltaPhi1, diff.deltaTheta1);
        hist_deltaPhi2_deltaTheta2_kstar_BG [i][cent]->Fill(diff.kstar, diff.deltaPhi2, diff.deltaTheta2);
        hist_chi22_chi12_kstar_BG           [i][cent]->Fill(diff.kstar, (A.chi2*B.chi2));
        hist_deltaR_kstar_BG                [i][cent]->Fill(diff.kstar, (A.R - B.R));
        hist_deltaZ_kstar_BG                [i][cent]->Fill(diff.kstar, (A.Z - B.Z));

        hist_dphi_dtheta_BG                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom_BG                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom_BG                   [i][cent]->Fill(B.mom, B.beta);
    }
}

void ILH::Analysis::CreateHistograms() {
    hist_pair_count_total = new TH1D("hist_pair_count_total", "Pair Count Total", 1000, 0, 3000);
    hist_pairs_count_confirmed = new TH1D("hist_pair_count_confirmed", "Pair Count Confirmed", 1000, 0, 3000);
    hist_px_py_pz = new TH3D("px_py_pz", "Px vs Py vs Pz", 200, -3000, 3000, 200, -3000, 3000, 200, -3000, 3000);
    hist_px_py = new TH2D("px_py", "Px vs Py", 200, -3000, 3000, 200, -3000, 3000);
    hist_py_pz = new TH2D("py_pz", "Py vs Pz", 200, -3000, 3000, 200, -3000, 3000);
    hist_pz_px = new TH2D("pz_px", "Pz vs Pz", 200, -3000, 3000, 200, -3000, 3000);

    for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        TString nameSig = TString::Format("flagFill_cent_%d", cent);
        this->hist_flagFill[cent] = new TH2D(nameSig, "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);

        TString nameSigBG = TString::Format("flagFill_cent_%d_BG", cent);
        this->hist_flagFill_BG[cent] =  new TH2D(nameSigBG, "", 1000, 0, 3000, FLAGS_NUMBER, -0.5, FLAGS_NUMBER - 0.5);
    }

    this->hist_qinv_wires = new TH2D("qinv_wires_sig", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);
    this->hist_qinv_wires_BG = new TH2D("qinv_wires_bg", "qinv_wires",2000,0, 3000, 20, -0.5, 19.5);

    this->hist_beta_mom_global = new TH2D("beta_mom_global", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    this->hist_mom_dedx_mdc_global = new TH2D("dedx_mdc_global", "mdc dedx(momentum)",1000,0, 3000, 1000, 0, 200);

    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
            for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        
        this->hist_deltaPhi1_deltaTheta1_kstar  [flag][cent] = new TH3D("dphi1_dtheta1_k", "k* vs \\Delta \\phi_1 vs \\Delta_theta_1",100,0,3000, 50, -360, 360, 50,-100,100);
        this->hist_deltaPhi2_deltaTheta2_kstar  [flag][cent] = new TH3D("dphi2_dtheta2_k", "k* vs \\Delta \\phi_2 vs \\Delta_theta_2",100,0,3000,  50, -360, 360, 50,-100,100);
        this->hist_dphi_dtheta                 [flag][cent] = new TH2D("dphi_dtheta", "DPhi vs DTheta",720,-360, 360, 720, -360, 360);
        this->hist_chi22_chi12_kstar            [flag][cent] = new TH2D("chi2_times_chi2_k", "k* vs\\chi_2^2 * \\chi_2^2",100,0,3000, 100, 0, 100);
        this->hist_deltaR_kstar                 [flag][cent] = new TH2D("dR_k", "k* vs\\Delta R",100,0,3000, 100, -150, 150);
        this->hist_deltaZ_kstar                 [flag][cent] = new TH2D("dZ_k", "k* vs \\Delta R",100,0,3000, 100, -150, 150);
        this->hist_beta_mom     [flag][cent] = new TH2D("beta_mom", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
        this->hist_kt_kstar     [flag][cent] = new TH2D("kt_kstar", "k_T vs k*", 1000, 0, 1000, 100, 0, 3000);
    
        this->hist_Signal     [flag][cent] = new TH1D("Signal", "Pair k* Signal", 1000, 0, 1000);

    
        this->hist_deltaPhi1_deltaTheta1_kstar_BG  [flag][cent] = new TH3D("dphi1_dtheta1_k_BG", "k* vs \\Delta \\phi_1 vs \\Delta_theta_1",100,0,3000, 50, -360, 360, 50,-100,100);
        this->hist_deltaPhi2_deltaTheta2_kstar_BG  [flag][cent] = new TH3D("dphi2_dtheta2_k_BG", "k* vs \\Delta \\phi_2 vs \\Delta_theta_2",100,0,3000,  50, -360, 360, 50,-100,100);
        this->hist_dphi_dtheta_BG                 [flag][cent] = new TH2D("dphi_dtheta_BG", "DPhi vs DTheta",720,-360, 360, 720, -360, 360);
        this->hist_chi22_chi12_kstar_BG            [flag][cent] = new TH2D("chi2_times_chi2_k_BG", "k* vs\\chi_2^2 * \\chi_2^2",100,0,3000, 100, 0, 100);
        this->hist_deltaR_kstar_BG                 [flag][cent] = new TH2D("dR_k_BG", "k* vs\\Delta R",100,0,3000, 100, -150, 150);
        this->hist_deltaZ_kstar_BG                 [flag][cent] = new TH2D("dZ_k_BG", "k* vs \\Delta R",100,0,3000, 100, -150, 150);
        this->hist_beta_mom_BG                    [flag][cent] = new TH2D("beta_mom_BG", "beta(momentum)",1000,0, 3000, 1000, 0, 1.1);
    
        this->hist_Background  [flag][cent] = new TH1D("Background", "Pair k* Signal", 1000, 0, 1000);

        if(USE_WIRES == 1)
            this->hist_wireDistance [flag][cent] = new TH1D("wire_distances_BG", "Wire Distances", 16, -1.5, 14.5);              
        
    }
}

void ILH::Analysis::SaveHistograms(TString outFileName) {
    TFile* outFile = new TFile(outFileName, "RECREATE");
    hist_beta_mom_global->Write();
    hist_mom_dedx_mdc_global->Write();
    hist_px_py_pz->Write();
    hist_px_py->Write();
    hist_py_pz->Write();
    hist_pz_px->Write();

    hist_pairs_count_confirmed->Divide(hist_pair_count_total);
    hist_pairs_count_confirmed->Write();

    for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
        this->hist_flagFill[cent]->Write();
        this->hist_flagFill_BG[cent]->Write();

        TString nameSig = TString::Format("flagFill_divided_cent_%d", cent);
        TH2D* aha = (TH2D*) this->hist_flagFill[cent]->Clone(nameSig);
        aha->Divide(this->hist_flagFill_BG[cent]);
        aha->Write();
    }

    this->hist_qinv_wires->Write();
    this->hist_qinv_wires_BG->Write();

    for(int flag = 0; flag < FLAGS_NUMBER; flag++)
        for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {

        TString nameSig = TString::Format("flag_%d_cent_%d", flag, cent);
        TDirectory* dirCent = outFile->mkdir(nameSig);
        dirCent->cd();

        this->hist_deltaPhi1_deltaTheta1_kstar  [flag][cent]->Write();
        this->hist_deltaPhi2_deltaTheta2_kstar  [flag][cent]->Write();
        this->hist_dphi_dtheta                 [flag][cent]->Write();
        this->hist_chi22_chi12_kstar            [flag][cent]->Write();
        this->hist_deltaR_kstar                 [flag][cent]->Write();
        this->hist_deltaZ_kstar                 [flag][cent]->Write();
        this->hist_beta_mom     [flag][cent]->Write();
        this->hist_kt_kstar     [flag][cent]->Write();
    
        this->hist_Signal     [flag][cent]->Write();

    
        this->hist_deltaPhi1_deltaTheta1_kstar_BG  [flag][cent]->Write();
        this->hist_deltaPhi2_deltaTheta2_kstar_BG  [flag][cent]->Write();
        this->hist_dphi_dtheta_BG                 [flag][cent]->Write();
        this->hist_chi22_chi12_kstar_BG            [flag][cent]->Write();
        this->hist_deltaR_kstar_BG                 [flag][cent]->Write();
        this->hist_deltaZ_kstar_BG                 [flag][cent]->Write();
        this->hist_beta_mom_BG                    [flag][cent]->Write();
    
        this->hist_Background  [flag][cent]->Write();

        if(USE_WIRES == 1)
            this->hist_wireDistance [flag][cent]->Write();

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
    bool mixingCondition = false;
    if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 0)
        mixingCondition = ((a.pType == ILH::ParticleType::PROTON) &&
            (b.pType == ILH::ParticleType::PROTON));

    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 1)
        mixingCondition = ((a.pType == ILH::ParticleType::DEUTERON) &&
            (b.pType == ILH::ParticleType::DEUTERON));

    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 2) 
        mixingCondition = !(a.pType == b.pType); //this will need to change if 3rd particle comes into play

    return mixingCondition;
}
