#include "Analysis.h"
#include "Configuration.h"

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
    if(USE_WIRES)
        diff.wires = ILH::Particle::GetWireDistances(A,B);

    if(USE_KINE == 2)
        diff.kstar = diff.kstar_kine; //simpler than wrtiting 20 ifs

    Long64_t flags = 0b0;

    //----------------------------------------- HERE PUT ALL THE DIFFERENT FLAGS THAT YOU WANT TO LOOK AT

    std::function<bool(double, double)> openingAngleCond = [A,B](double phi, double theta) -> bool {
        if(((TMath::Abs(A.theta1 - B.theta1) < theta) && (TMath::Abs(A.phi1-B.phi1) < phi)))
            return false;
        else return true;
    };

    //for cut ref histogram
    int binX = this->cut_hist_dphi_dtheta_proton->GetXaxis()->FindBin(diff.deltaPhi1);
    int binY = this->cut_hist_dphi_dtheta_proton->GetYaxis()->FindBin(diff.deltaTheta1);

    /*
    if(this->cut_hist_dphi_dtheta_deuteron->GetBinContent(binX, binY) <= cutoff) flags |= (1<< X);
    */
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
    //if(this->cut_hist_dphi_dtheta_proton_deuteron->GetBinContent(binX, binY) >= 0.9) flags |= (1 << 1);
    //if(this->cut_hist_dphi_dtheta_proton_deuteron->GetBinContent(binX, binY) >= 0.92) flags |= (1 << 2);
    //if(this->cut_hist_dphi_dtheta_proton_deuteron->GetBinContent(binX, binY) >= 0.94) flags |= (1 << 3);
    if(openingAngleCond(14.32, 2.29)) flags |= (1 << 1);
    if(openingAngleCond(16, 7)) flags |= (1 << 2);

    hist_pair_count_total->Fill(diff.kstar);
    if(A.isAccuratePerSim && B.isAccuratePerSim)
        hist_pairs_count_confirmed->Fill(diff.kstar);

    if(sigOrBG == 0)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill[cent]->Fill(diff.kstar, i);

        hist_Signal                     [i][cent]->Fill(diff.kstar);
        if(USE_KINE > 0)
            hist_Signal_Kine                [i][cent]->Fill(diff.kstar_kine);

        hist_kt_kstar     [i][cent]->Fill(kT, diff.kstar);

        hist_dphi_dtheta                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom                   [i][cent]->Fill(B.mom, B.beta);
        if(USE_KINE == 1)
            hist_sim_vs_kine            [i][cent]->Fill(diff.kstar, diff.kstar_kine);
    }

    else if(sigOrBG == 1)
    for(int i = 0; i < FLAGS_NUMBER; i++) {
        if(!(flags & (1 << i)))
            continue;
        hist_flagFill_BG[cent]->Fill(diff.kstar, i);

        hist_Background                    [i][cent]->Fill(diff.kstar);
        if(USE_KINE > 0)
            hist_Background_Kine               [i][cent]->Fill(diff.kstar_kine);

        hist_dphi_dtheta_BG                [i][cent]->Fill(diff.deltaPhi1, diff.deltaTheta1);
        hist_beta_mom_BG                   [i][cent]->Fill(A.mom, A.beta);
        hist_beta_mom_BG                   [i][cent]->Fill(B.mom, B.beta);
    }
}

void ILH::Analysis::CreateHistograms() {
    TH1::SetDefaultSumw2();

    hist_pair_count_total = new TH1D("hist_pair_count_total", "Pair Count Total", 1000, 0, 3000);
    hist_pairs_count_confirmed = new TH1D("hist_pair_count_confirmed", "Pair Count Confirmed", 1000, 0, 3000);
    hist_px_py_pz = new TH3D("px_py_pz", "Px vs Py vs Pz", 100, -3000, 3000, 100, -3000, 3000, 100, -3000, 3000);
    hist_px_py = new TH2D("px_py", "Px vs Py", 200, -3000, 3000, 200, -3000, 3000);
    hist_py_pz = new TH2D("py_pz", "Py vs Pz", 200, -3000, 3000, 200, -3000, 3000);
    hist_pz_px = new TH2D("pz_px", "Pz vs Pz", 200, -3000, 3000, 200, -3000, 3000);

    hist_single_px  = new TH1D("px_single", "px", 200, 0, 3000);
    hist_single_py  = new TH1D("py_single", "py", 200, 0, 3000);
    hist_single_pz  = new TH1D("pz_single", "pz", 200, 0, 3000);
    hist_single_E  = new TH1D("e_single", "E", 200, 0, 3000);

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

    for (int flag = 0; flag < FLAGS_NUMBER; ++flag) {
        for (int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; ++cent) {

            hist_dphi_dtheta[flag][cent] = new TH2D(Form("%d_%d_dphi_dtheta", flag, cent), "DPhi vs DTheta", 2000, -360, 360, 2000, -360, 360);
            hist_beta_mom[flag][cent] = new TH2D(Form("%d_%d_beta_mom", flag, cent), "beta(momentum)", 1000, 0, 3000, 1000, 0, 1.1);
            hist_kt_kstar[flag][cent] = new TH2D(Form("%d_%d_kt_kstar", flag, cent), "k_{T} vs k*", 1000, 0, 1000, 100, 0, 3000);

            hist_Signal[flag][cent] = new TH1D(Form("%d_%d_Signal", flag, cent), "Pair k* Signal", 1000, 0, 1000);
            hist_Signal_Kine[flag][cent] = new TH1D(Form("%d_%d_Signal_Kine", flag, cent), "Pair k* Signal Kine", 1000, 0, 1000);

            hist_dphi_dtheta_BG[flag][cent] = new TH2D(Form("%d_%d_dphi_dtheta_BG", flag, cent), "DPhi vs DTheta", 2000, -360, 360, 2000, -360, 360);
            hist_beta_mom_BG[flag][cent] = new TH2D(Form("%d_%d_beta_mom_BG", flag, cent), "beta(momentum)", 1000, 0, 3000, 1000, 0, 1.1);

            hist_Background[flag][cent] = new TH1D(Form("%d_%d_Background", flag, cent), "Pair k* Background", 1000, 0, 1000);
            hist_Background_Kine[flag][cent] = new TH1D(Form("%d_%d_Background_Kine", flag, cent), "Pair k* Background Kine", 1000, 0, 1000);

            hist_sim_vs_kine[flag][cent] = new TH2D(Form("%d_%d_Sim_vs_Recon", flag, cent), "k*sim vs k*recon", 200, 0, 1000, 200, 0, 1000);

            if (USE_WIRES == 1) hist_wireDistance[flag][cent] = new TH1D(Form("%d_%d_wire_distances_BG", flag, cent), "Wire Distances", 16, -1.5, 14.5);
        }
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

    hist_single_px->Write();
    hist_single_py->Write();
    hist_single_pz->Write();
    hist_single_E->Write();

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

        this->hist_dphi_dtheta                 [flag][cent]->Write();
        this->hist_beta_mom     [flag][cent]->Write();
        this->hist_kt_kstar     [flag][cent]->Write();
    
        this->hist_Signal     [flag][cent]->Write();
        this->hist_Signal_Kine     [flag][cent]->Write();

        this->hist_dphi_dtheta_BG                 [flag][cent]->Write();
        this->hist_beta_mom_BG                    [flag][cent]->Write();
    
        this->hist_Background  [flag][cent]->Write();
        this->hist_Background_Kine  [flag][cent]->Write();

        this->hist_sim_vs_kine[flag][cent]->Write();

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

void ILH::Analysis::MixAndClearAllPlatesCent()
{
    for(int centrality = 0; centrality < CENTRALITY_CLASSES_NUMBER; centrality++) 
        for(int plate = 0; plate < 15; plate++) 
            if(this->event_buffer[centrality][plate].size() > MIX_SIZE) {
                this->Mixing(centrality, plate);
                this->event_buffer[centrality][plate].clear();
            }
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
