#include "hydraRootIncludes.h"
#include "Analysis.h"

#if IS_SIM
using HParticle = HParticleCandSim;
#else
using HParticle = HParticleCand;
#endif


Int_t getTargetPlateNumber(Double_t eventZvertex) //for Mar19 data
{ 
	if(eventZvertex >= -63 && eventZvertex < -60) return 1;
    else if(eventZvertex >= -60 && eventZvertex < -56.5) return 2;
    else if(eventZvertex >= -56.5 && eventZvertex < -53) return 3;
    else if(eventZvertex >= -53 && eventZvertex < -49) return 4;
    else if(eventZvertex >= -49 && eventZvertex < -45.5) return 5;
    else if(eventZvertex >= -45.5 && eventZvertex < -42) return 6;
    else if(eventZvertex >= -42 && eventZvertex < -39) return 7;
    else if(eventZvertex >= -39 && eventZvertex < -35.5) return 8;
    else if(eventZvertex >= -35.5 && eventZvertex < -31.5) return 9;
    else if(eventZvertex >= -31.5 && eventZvertex < -28) return 10;
    else if(eventZvertex >= -28 && eventZvertex < -24.5) return 11;
    else if(eventZvertex >= -24.5 && eventZvertex < -21) return 12;
    else if(eventZvertex >= -21 && eventZvertex < -16.5) return 13;
    else if(eventZvertex >= -16.5 && eventZvertex < -13.5) return 14;
    else if(eventZvertex >= -13.5 && eventZvertex < -11) return 15;
    else return -1;
}


class AnalysisWrapper {
private:
    //parameters needed to run jobs on farm
    TString m_inputList = "";
    TString m_outfile = "test.root";
    Long64_t m_nEventsDesired = -1;
    Int_t m_maxFiles = 1;

    Long64_t m_nEvents;
    Int_t m_eCentEst;
    Int_t m_eCentClass;
    Int_t m_eEPcorr;

    //classes needed to get to the event data
    HLoop* m_loop;
    HParticleTrackSorter m_sorter;
    HParticleEvtChara m_evtChara;
    HCategory* m_particleCandCat;
    HCategory* m_particleInfoCat;

    HCategory* m_geantKineCat;
    HGeantKine* m_geantKine;


    //hydra classes with information about colisions
    HParticle* m_particleCand; // current reconstructed track info
    HEventHeader* m_eventHeader;    // meta information about event
    HParticleEvtInfo* m_particleInfo; // more information about the event

    //shit doesnt work on older hydra
    HParticleMetaMatcher* m_matcher;
    HParticleWireInfo m_wireInfo;

    bool setUpHadesObj() {
        this->m_loop = new HLoop(kTRUE);
        gHades->setBeamTimeID(HADES::kMar19); //all analysis I do is on mar19 beam

        //setup needed for wire data reconstuction
        Int_t mdcMods[6][4]=
            { {1,1,1,1},
            {1,1,1,1},
            {1,1,1,1},
            {1,1,1,1},
            {1,1,1,1},
            {1,1,1,1} };
        HDst::setupSpectrometer("mar19",mdcMods,"rich,mdc,tof,rpc,shower,wall,start,tbox");

        if(IS_SIM == 0)
            HDst::setupParameterSources("root","","/cvmfs/hadessoft.gsi.de/param/real/mar19/allParam_Mar19_gen6_18112024.root","MAR19_dst_gen6");
        if(IS_SIM == 1)
            HDst::setupParameterSources("root","","/cvmfs/hadessoft.gsi.de/param/sim/mar19/allParam_mar19_sim_run_16000_gen6_26102024.root","MAR19_dst_gen6");

        return true;
    }

    void loadFiles(const TString& path) {
        if(m_maxFiles == -1)
            m_loop->addMultFiles(m_inputList); 
        else {
            Int_t nFiles = 0;
            TString inputFolder = path; //path to real dts, mar19, gen5, day70
            
            TSystemDirectory* inputDir = new TSystemDirectory("inputDir", inputFolder);
            TList* files = inputDir->GetListOfFiles();

            for (Int_t i = 0; i <= files->LastIndex() && nFiles < m_maxFiles; i++){
                if(((TSystemFile*) files->At(i))->IsDirectory()) 
                    continue;
                if(TString(((TSystemFile*)files->At(i))->GetName()).Contains("accepted") && !IS_SIM) { 
                    m_loop->addFile(inputFolder + "/" + ((TSystemFile*) files->At(i))->GetName());
                    nFiles++;
                }
                else if(IS_SIM) { //sim files don't have "accepted" and "rejected"
                    m_loop->addFile(inputFolder + "/" + ((TSystemFile*) files->At(i))->GetName());
                    nFiles++;
                }
            }
        }
    }

    //technical memory side of getting data from files
    void setLoopInputsAndGetEntries() {
        if(!m_loop->setInput("-*,+HParticleCand,+HParticleEvtInfo,+HParticleBtRing,+HGeantKine,+HWallHit")){
            cout<<"#setInput - can't read categories!"<< endl;
            exit(1);
        }

        m_loop->getChain()->SetCacheSize(8e6); //8Mb
        m_loop->getChain()->AddBranchToCache("*", kTRUE);
        m_loop->getChain()->StopCacheLearningPhase();

        m_nEvents = m_loop->getEntries();
        if (m_nEventsDesired < m_nEvents && m_nEventsDesired >= 0){
            m_nEvents = m_nEventsDesired;
        }

        m_loop->printCategories();
        m_loop->printChain();
    }

    void getCategoriesAndMetaMatcher() {
        m_particleCandCat = HCategoryManager::getCategory(catParticleCand);
        m_particleInfoCat = HCategoryManager::getCategory(catParticleEvtInfo);

        if(IS_SIM && USE_KINE) {
            m_geantKineCat =  HCategoryManager::getCategory(catGeantKine);
            if(!m_geantKineCat) {
                std::cout << " ---------------------- KINE HAS NOT BEEN FOUND !!!!!!!!!!!!----";
                exit(1);
            }
        }

        if(USE_WIRES == 1) {
            HTaskSet *masterTaskSet = gHades->getTaskSet("all");
            m_matcher = new HParticleMetaMatcher();
            m_matcher->setDebug();
            m_matcher->setUseEMC(kFALSE);
            masterTaskSet->add(m_matcher);
        }

        if(!m_particleCandCat || !m_particleInfoCat) {
            std::cout << "RIP";
            exit(1);
        }
    }

    void setUpEvtChara() {
        TString ParameterfileEvChara = "/lustre/nyx/hades/user/bkardan/param/centrality_epcorr_mar19_ag158ag_3200A_glauber_gen5_pass3_2021_08.root";
        if(!m_evtChara.setParameterFile(ParameterfileEvChara)){
            cout<<"#evtChara - Parameterfile not found !!!"<< endl;
            exit(1);
        }
        if(!m_evtChara.init()) {
            cout <<"#evtChara - HParticleEvtChara cannot init!!!"<< endl;
            exit(1);
        }

        //read about it more later!
        m_eCentEst   = HParticleEvtChara::kTOFRPC; //selection method - TOF+RPC hits (default)
        m_eCentClass = HParticleEvtChara::k5; //interval - 10% (widely used), changed to 5 so it would work better in higher centrality
        m_eEPcorr    = HParticleEvtChara::kDefault; //event plane correction option (default)

        m_evtChara.printCentralityClass(m_eCentEst, m_eCentClass);
        cout << "Selected EPcorrection method is:  "  << m_evtChara.getStringEventPlaneCorrection(m_eEPcorr) << endl;
    }

    std::array<std::vector<int>, 24> CreateTrackLayers(const HParticleWireInfo &wi)
    {
        std::array<std::vector<int>, 24> array;

        for (std::size_t mod = 0; mod < 4; ++mod)
            for (std::size_t lay = 0; lay < 6; ++lay)
            {
                std::vector<int> tmpVec;

                if (wi.ar[mod][lay][0] > -1)
                    tmpVec.push_back(static_cast<int>(wi.ar[mod][lay][0]));
                if (wi.ar[mod][lay][1] > -1)
                    tmpVec.push_back(static_cast<int>(wi.ar[mod][lay][1]));

                array[mod * 6 + lay] = tmpVec;
            }

        return array;
    }

    void setUpCuts(ILH::Analysis* analysis) {
        TFile* protonCuts = new TFile("/lustre/hades/user/mwitkows/cuts/protonCuts.root","open");

        TFile* deuteronCuts_dEdx = new TFile("/lustre/hades/user/mwitkows/cuts/Mar19AgAg1580_Gen6.root", "open"); //yoinked from somewhere
        TFile* deuteronCuts_betaMom = new TFile("/lustre/hades/user/mwitkows/cuts/deuteronCuts.root", "open");

        TFile* histogramCut_dphi_theta_deu = new TFile("/lustre/hades/user/mwitkows/cuts/histogram_cut_dd.root", "open");
        analysis->cut_hist_dphi_dtheta_deuteron = histogramCut_dphi_theta_deu->Get<TH2D>("cut");

        TFile* histogramCut_dphi_theta_pp = new TFile("/lustre/hades/user/mwitkows/cuts/histogram_cut_pp.root", "open");
        analysis->cut_hist_dphi_dtheta_proton = histogramCut_dphi_theta_pp->Get<TH2D>("cut");

        TFile* histogramCut_dphi_theta_pd = new TFile("/lustre/hades/user/mwitkows/cuts/histogram_cut_pd.root", "open");
        analysis->cut_hist_dphi_dtheta_proton_deuteron = histogramCut_dphi_theta_pp->Get<TH2D>("cut");

        analysis->m_cutPBetaProtonToFbetaMom = protonCuts->Get<TCutG>("cut_ToFs2");
        analysis->m_cutPBetaProtonRPCbetaMom = protonCuts->Get<TCutG>("cut_RPCs2"); 

        analysis->m_cutPBetaDeuteronToFdEdx = deuteronCuts_dEdx->Get<TCutG>("tcgPdEdxMDCDeuteronRPC2Sig");
        analysis->m_cutPBetaDeuteronRPCdEdx = deuteronCuts_dEdx->Get<TCutG>("tcgPdEdxMDCDeuteronTOF2Sig");

        analysis->m_cutPBetaDeuteronToFbetaMom = deuteronCuts_betaMom->Get<TCutG>("cut_ToFs2"); 
        analysis->m_cutPBetaDeuteronRPCbetaMom = deuteronCuts_betaMom->Get<TCutG>("cut_RPCs2"); 

        if(!analysis->m_cutPBetaProtonRPCbetaMom) {
            std::cout << "didn't get the cuts for protons!";
            exit(1);
        }
        if(!analysis->m_cutPBetaDeuteronRPCdEdx || !analysis->m_cutPBetaDeuteronToFbetaMom) {
            std::cout << "didn't get the cuts for deuterons!";
            exit(1);
        }

        protonCuts->Close();
        deuteronCuts_dEdx->Close();
        deuteronCuts_betaMom->Close();
        histogramCut_dphi_theta_deu->Close();
        histogramCut_dphi_theta_pp->Close();
        histogramCut_dphi_theta_pd->Close();
    }

    void FillSignal(int centrality, ILH::Event& event, ILH::Analysis* analysis) {
         if(centrality > 0 && centrality <= 2 ) {
            analysis->FillSignal(event, 0);
            analysis->event_buffer[0][event.plate -1].push_back(event);
        }
        if(centrality > 2 && centrality <= 4 ) {
            analysis->FillSignal(event, 1);
            analysis->event_buffer[1][event.plate -1].push_back(event);
        }
        if(centrality > 4 && centrality <= 8 ) {
            analysis->FillSignal(event, 2);
            analysis->event_buffer[2][event.plate -1].push_back(event);
        }
    }

    void hgeantkineLoop() {
        #if IS_SIM && USE_KINE && USE_KINE_FULL
        Long64_t eventNumber = 0;

        ILH::Analysis* analysis = new ILH::Analysis();

        this->setUpCuts(analysis);

        for(Long64_t event = 0; event < m_nEvents; event++ ) {
            Int_t nbytes = m_loop->nextEvent(event); //get event

            HTool::printProgress(event, m_nEvents, 1, "Analyzed events: ");

            m_eventHeader = gHades->getCurrentEvent()->getHeader();
            m_particleInfo = HCategoryManager::getObject(m_particleInfo, m_particleInfoCat, 0);

            Int_t nTracks = m_geantKineCat->getEntries();//--------------------
            HGeomVector EventVertex = m_eventHeader->getVertexReco().getPos();

            if (!m_particleInfo->isGoodEvent(Particle::kGoodVertexClust)
                || !m_particleInfo->isGoodEvent(Particle::kGoodVertexCand)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTART)
                || !m_particleInfo->isGoodEvent(Particle::kNoFlashMDC)
                || !m_particleInfo->isGoodEvent(Particle::kGoodTRIGGER)
                || !m_particleInfo->isGoodEvent(Particle::kNoVETO)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTARTVETO)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTARTMETA)
                || !m_particleInfo->isGoodEvent(Particle::kNoSTART)) continue;
        
            //-------------------------------------------------------------------------------
            // Centrality & plate selection
            //-------------------------------------------------------------------------------

            Int_t centrality = m_evtChara.getCentralityClass(m_eCentEst, m_eCentClass);
            //1(0-10%) - 7(60-70%) ... 0:Overflow max:Underflow
            //1(0-5%) 2(5-10%) 3(10-15%), when set on k5
            
            Int_t plate = getTargetPlateNumber(EventVertex.getZ());
            //number between 1-15, -1 means outside the target

            if(centrality<1 || centrality>8 || plate<1) continue;
            //take 0-40% centrality with good plate

            //----------------------------- SET UP EVENTS TO GET INTO THE BUFFERS ----------------------

            ILH::Event event_struct;
            event_struct.eventID = eventNumber;
            event_struct.centrality = centrality;
            event_struct.plate = plate;

            eventNumber++;

            //loop po całej kategorii hgeantkine
            for (Int_t track = 0; track < nTracks; track++) {
                m_geantKine = HCategoryManager::getObject(m_geantKine, m_geantKineCat, track);

                // --------------- Get information required for cuts ---------------

                if(!m_geantKine->isPrimary()) 
                        continue;

                HGeomVector v;
                m_geantKine->getMomentum(v);

                const Short_t system   = m_geantKine -> getSystem(); //change
                const Double_t mom   = v.length();  //check if this is equiv to getMoem
   
                // -------------- global histograms filling --------------------
                analysis->hist_mom_dedx_mdc_global->Fill(mom, 0);  
                analysis->hist_beta_mom_global->Fill(mom, 0); 


                //-------------------------------- PARTICLE DETECTION CUTS ---------------------------------------            
                bool passConditionRPC_proton = (m_geantKine->getID() == 14) && system == 0;

                bool passConditionTof_proton = (m_geantKine->getID() == 14) && system == 1;
                
                bool passConditionRPC_deuteron = (m_geantKine->getID() == 45) && system == 0;

                bool passConditionTof_deuteron = (m_geantKine->getID() == 45) && system == 1;

                // --------- analysis -------------------------------------------------------------
                if(passConditionRPC_proton || passConditionTof_proton || passConditionRPC_deuteron || passConditionTof_deuteron) {  
                    
                    ILH::ParticleType type;
                    if(passConditionRPC_proton || passConditionTof_proton)
                        type = ILH::ParticleType::PROTON;
                    else if(passConditionRPC_deuteron || passConditionTof_deuteron)
                        type = ILH::ParticleType::DEUTERON;
                    


                    ILH::Particle particleObj;//calcs 4mom-vector in constr
                    particleObj.theta1 = m_geantKine->getThetaDeg();
                    particleObj.phi1 = m_geantKine->getPhiDeg();
                    particleObj.pType = type;

                    particleObj.isAccuratePerSim = true; //by nature of it being full sim


                    TLorentzVector kineVec(v.X(), v.Y(), v.Z(), m_geantKine->getE());
                    particleObj.momentumVector = kineVec;
                    
                    if (mom < 400) continue;

                    // ------------ fill single particle momenta histograms (here not higher cuz kine) ----------
                    analysis->hist_px_py_pz->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                    analysis->hist_px_py->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y());
                    analysis->hist_py_pz->Fill(particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                    analysis->hist_pz_px->Fill(particleObj.momentumVector.Z(), particleObj.momentumVector.X());


                    if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 0 && type == ILH::ParticleType::PROTON)
                        event_struct.particles.push_back(particleObj);
                    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 1 && type == ILH::ParticleType::DEUTERON)
                        event_struct.particles.push_back(particleObj);
                    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 2 && (type == ILH::ParticleType::DEUTERON || type == ILH::ParticleType::PROTON))
                        event_struct.particles.push_back(particleObj);
                }
                
            }

            this->FillSignal(centrality, event_struct, analysis);
            analysis->MixAndClearAllPlatesCent();
        }

        analysis->SaveHistograms(m_outfile);
        delete analysis;
        #endif
    }

    void analysisLoop() {
        Long64_t eventNumber = 0;

        ILH::Analysis* analysis = new ILH::Analysis();

        this->setUpCuts(analysis);

        for(Long64_t event = 0; event < m_nEvents; event++ ) {
            Int_t nbytes = m_loop->nextEvent(event); //get event

            HTool::printProgress(event, m_nEvents, 1, "Analyzed events: ");

            m_eventHeader = gHades->getCurrentEvent()->getHeader();
            m_particleInfo = HCategoryManager::getObject(m_particleInfo, m_particleInfoCat, 0);
            Int_t nTracks = m_particleCandCat->getEntries();
            HGeomVector EventVertex = m_eventHeader->getVertexReco().getPos();

            if (!m_particleInfo->isGoodEvent(Particle::kGoodVertexClust)
                || !m_particleInfo->isGoodEvent(Particle::kGoodVertexCand)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTART)
                || !m_particleInfo->isGoodEvent(Particle::kNoFlashMDC)
                || !m_particleInfo->isGoodEvent(Particle::kGoodTRIGGER)
                || !m_particleInfo->isGoodEvent(Particle::kNoVETO)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTARTVETO)
                || !m_particleInfo->isGoodEvent(Particle::kGoodSTARTMETA)
                || !m_particleInfo->isGoodEvent(Particle::kNoSTART)) continue;
        
            //-------------------------------------------------------------------------------
            // Centrality & plate selection
            //-------------------------------------------------------------------------------

            Int_t centrality = m_evtChara.getCentralityClass(m_eCentEst, m_eCentClass);
            //1(0-10%) - 7(60-70%) ... 0:Overflow max:Underflow
            //1(0-5%) 2(5-10%) 3(10-15%), when set on k5
            
            Int_t plate = getTargetPlateNumber(EventVertex.getZ());
            //number between 1-15, -1 means outside the target

            if(centrality<1 || centrality>8 || plate<1) continue;
            //take 0-40% centrality with good plate

            //----------------------------- SET UP EVENTS TO GET INTO THE BUFFERS ----------------------

            ILH::Event event_struct;
            event_struct.eventID = eventNumber;
            event_struct.centrality = centrality;
            event_struct.plate = plate;

            eventNumber++;


            //---------------------------------------------------------------
            m_sorter.cleanUp();
            m_sorter.resetFlags(kTRUE,kTRUE,kTRUE,kTRUE);
            m_sorter.fill(HParticleTrackSorter::selectHadrons); // fill only with good hadrons
            m_sorter.selectBest(Particle::kIsBestRKSorter, Particle::kIsHadronSorter);

            for (Int_t track = 0; track < nTracks; track++) {
                m_particleCand = HCategoryManager::getObject(m_particleCand, m_particleCandCat, track); //get out particle

                if(IS_SIM && USE_KINE) {
                    HParticleCandSim* particleCand = HCategoryManager::getObject(particleCand, m_particleCandCat, track);
                    int geantTrack = particleCand->getGeantTrack();
                    m_geantKine = dynamic_cast<HGeantKine*>(m_geantKineCat->getObject(geantTrack-1));             
                }

                if (!m_particleCand->isFlagBit(Particle::kIsUsed)){ /*check if passed through sorter*/ continue; }

                // --------------- Get information required for cuts ---------------
                const Short_t system   = m_particleCand -> getSystemUsed(); //whatever we hit RPC(0) or TOF(1)
                const Double_t mom   = m_particleCand -> getMomentum();
                const Double_t beta   = m_particleCand -> getBeta();
                const Double_t mdcDeDx = m_particleCand->getMdcdEdx();

                // -------------- global histograms filling --------------------
                analysis->hist_mom_dedx_mdc_global->Fill(mom, mdcDeDx);  
                analysis->hist_beta_mom_global->Fill(mom, beta); 


                //-------------------------------- PARTICLE DETECTION CUTS ---------------------------------------            
                bool passConditionRPC_proton = 
                (system == 0) && analysis->m_cutPBetaProtonRPCbetaMom->IsInside(mom, beta);

                bool passConditionTof_proton = 
                (system == 1) && analysis->m_cutPBetaProtonToFbetaMom->IsInside(mom, beta);
                
                bool passConditionRPC_deuteron = 
                    (system == 0) && analysis->m_cutPBetaDeuteronRPCbetaMom->IsInside(mom, beta) 
                    && analysis->m_cutPBetaDeuteronRPCdEdx->IsInside(mom, mdcDeDx);

                bool passConditionTof_deuteron = 
                    (system == 1) && analysis->m_cutPBetaDeuteronToFbetaMom->IsInside(mom, beta) 
                    && analysis->m_cutPBetaDeuteronToFdEdx->IsInside(mom, mdcDeDx);

                // --------- analysis -------------------------------------------------------------
                if(passConditionRPC_proton || passConditionTof_proton || passConditionRPC_deuteron || passConditionTof_deuteron) {  
                    
                    ILH::ParticleType type;
                    if(passConditionRPC_proton || passConditionTof_proton) {
                        if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 1)
                            continue;
                        type = ILH::ParticleType::PROTON;
                    }
                    else if(passConditionRPC_deuteron || passConditionTof_deuteron) {
                        if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 0)
                            continue;
                        type = ILH::ParticleType::DEUTERON;
                    }
                    
                    ILH::Particle particleObj(m_particleCand, type);//calcs 4mom-vector in constr

                    if(particleObj.mom < 400) continue;

                    // ---------- for purity checking ------------
                    particleObj.isAccuratePerSim = false;
                    #if IS_SIM //will not compile since no getGeantPID in HParticleCand
                        if((passConditionRPC_proton  || passConditionTof_proton) && m_particleCand->getGeantPID() == 14)
                            particleObj.isAccuratePerSim = true;
                        if((passConditionRPC_deuteron  || passConditionTof_deuteron) && m_particleCand->getGeantPID() == 45)
                            particleObj.isAccuratePerSim = true;
                    #endif

                    // ------------ fill single particle momenta histograms (here not higher cuz kine) ----------

                    if(USE_WIRES) {
                        this->m_matcher->getWireInfoDirect(m_particleCand, m_wireInfo);
                        std::array<std::vector<int>, 24> wires = CreateTrackLayers(m_wireInfo);
                        particleObj.wires = wires;
                    }

                    //rewrite this later because holy shit my eyes hurt
                    if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 0 && type == ILH::ParticleType::PROTON) {
                        event_struct.particles.push_back(particleObj);
                        analysis->hist_single_px->Fill(particleObj.momentumVector.X());
                        analysis->hist_single_py->Fill(particleObj.momentumVector.Y());
                        analysis->hist_single_pz->Fill(particleObj.momentumVector.Z());
                        analysis->hist_single_E->Fill(particleObj.momentumVector.E());

                        analysis->hist_px_py_pz->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_px_py->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y());
                        analysis->hist_py_pz->Fill(particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_pz_px->Fill(particleObj.momentumVector.Z(), particleObj.momentumVector.X());
                    }
                    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 1 && type == ILH::ParticleType::DEUTERON) {
                        event_struct.particles.push_back(particleObj);
                        analysis->hist_single_px->Fill(particleObj.momentumVector.X());
                        analysis->hist_single_py->Fill(particleObj.momentumVector.Y());
                        analysis->hist_single_pz->Fill(particleObj.momentumVector.Z());
                        analysis->hist_single_E->Fill(particleObj.momentumVector.E());

                        analysis->hist_px_py_pz->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_px_py->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y());
                        analysis->hist_py_pz->Fill(particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_pz_px->Fill(particleObj.momentumVector.Z(), particleObj.momentumVector.X());
                    }
                    else if(PARTICLE_PAIR_TYPE_TO_CONSIDER == 2 && (type == ILH::ParticleType::DEUTERON || type == ILH::ParticleType::PROTON)){
                        event_struct.particles.push_back(particleObj);
                        analysis->hist_single_px->Fill(particleObj.momentumVector.X());
                        analysis->hist_single_py->Fill(particleObj.momentumVector.Y());
                        analysis->hist_single_pz->Fill(particleObj.momentumVector.Z());
                        analysis->hist_single_E->Fill(particleObj.momentumVector.E());

                        analysis->hist_px_py_pz->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_px_py->Fill(particleObj.momentumVector.X(), particleObj.momentumVector.Y());
                        analysis->hist_py_pz->Fill(particleObj.momentumVector.Y(), particleObj.momentumVector.Z());
                        analysis->hist_pz_px->Fill(particleObj.momentumVector.Z(), particleObj.momentumVector.X());
                    }
                }
                
            }

            this->FillSignal(centrality, event_struct, analysis);
            analysis->MixAndClearAllPlatesCent();
        }

        analysis->SaveHistograms(m_outfile);
        delete analysis;
    }

public:
    bool RunAnalysis() {
        this->setUpHadesObj();

        if(!IS_SIM)
            this->loadFiles("/lustre/nyx/hades/dst/mar19/gen6/ag158ag/3200A/070/root"); //path to gen6 silver-silver collisions dsts

        if(IS_SIM)
            this->loadFiles("/lustre/nyx/hades/dstsim/mar19/ag1580ag/gen6/bmax8.6/no_enhancement_gcalor/root/"); //path to simulations

        this->setLoopInputsAndGetEntries();
        this->getCategoriesAndMetaMatcher();

        m_sorter.init();

        this->setUpEvtChara();

        if(USE_KINE_FULL)
            this->hgeantkineLoop(); //this loops over all particles created in before geant
        else
            this->analysisLoop();
        

        return true;
    }

    AnalysisWrapper() {
        m_inputList = "";
        m_outfile = "data.root";
        m_nEventsDesired = -1;
        m_maxFiles = 1;
    }

    AnalysisWrapper(TString inputlist, TString outfile, Long64_t nEventsDesired, Int_t maxFiles)
        :m_inputList(inputlist), m_outfile(outfile), m_nEventsDesired(nEventsDesired), m_maxFiles(maxFiles) {}

    ~AnalysisWrapper() {}
};
