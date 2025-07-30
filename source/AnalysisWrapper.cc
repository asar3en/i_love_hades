#include "hydraRootIncludes.h"

namespace ILH {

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

    //hydra classes with information about colisions
    HParticleCand* m_particleCand; // current reconstructed track info
    HEventHeader* m_eventHeader;    // meta information about event
    HParticleEvtInfo* m_particleInfo; // more information about the event

    //classes needing higher hydra version, they reconstruct the information about MDC wires hit by a track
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
        HDst::setupParameterSources("root","","/cvmfs/hadessoft.gsi.de/param/real/mar19/allParam_Mar19_gen5_13042021.root","MAR19_dst_gen5");
    }

    void loadFiles(const std::string& path) {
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
                if(TString(((TSystemFile*)files->At(i))->GetName()).Contains("accepted")) {
                    m_loop->addFile(inputFolder + "/" + ((TSystemFile*) files->At(i))->GetName());
                    nFiles++;
                }
            }
        }
    }

    //techincal memory side of getting data from files
    void setLoopInputsAndGetEntries() {
        if(!m_loop->setInput("-*,+HParticleCand,+HParticleEvtInfo")){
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

        HTaskSet *masterTaskSet = gHades->getTaskSet("all");
        m_matcher = new HParticleMetaMatcher();
        m_matcher->setDebug();
	    m_matcher->setUseEMC(kFALSE);
        masterTaskSet->add(m_matcher);

        if(!m_particleCandCat | !m_particleInfoCat) {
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

    void analysisLoop() {

    }

public:
    bool RunAnalysis() {
        this->setUpHadesObj();
        this->loadFiles("/lustre/nyx/hades/dst/mar19/gen6/ag158ag/3200A/070/root"); //path to gen6 silver-silver collisions dsts
        this->setLoopInputsAndGetEntries();
        this->getCategoriesAndMetaMatcher();

        m_sorter.init();

        this->setUpEvtChara();
        this->analysisLoop();

        return true;
    }



    AnalysisWrapper(TString inputlist, TString outfile, Long64_t nEventsDesired, Int_t maxFiles)
        :m_inputList(inputlist), m_outfile(outfile), m_nEventsDesired(nEventsDesired), m_maxFiles(maxFiles) {}

    ~AnalysisWrapper() {}
};

}