#ifndef _HYDRA_ROOT_INCLUDES_
#define _HYDRA_ROOT_INCLUDES_

#include "Configuration.h"

//c++ language includes used in almost every  file
#include <iostream>
#include <vector>
#include <random>
#include <functional> 
#include <cmath>

//root includes - also used in most files
#include "TRandom3.h"

//file stuff
#include "TObject.h"
#include "TROOT.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TSystemDirectory.h"

//types stuff
#include "TString.h"
#include "TMath.h"
#include "TLorentzVector.h"

// histogram stuff
#include "TCutG.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TList.h"
#include "TTree.h"


// HYDRA includes

#include "hloop.h"
#include "hcategorymanager.h"
#include "htool.h"
#include "htime.h"
#include "emcdef.h"
#include "hphysicsconstants.h"
#include "hparticlestructs.h"
#include "hparticletracksorter.h"
#include "hparticletool.h"

#include "heventheader.h"
#include "hparticleevtinfo.h"
#include "hgeantheader.h"
#include "hparticlecand.h"
#include "hparticlecandsim.h"
#include "hgeantkine.h"
#include "hstartdef.h"
#include "hstart2hit.h"
#include "hstart2raw.h"
#include "hstart2cal.h"

#include "hparticleanglecor.h"
#include "hparticleevtchara.h"

#include <hparticlemetamatcher.h>
#include "hdst.h"


//this is important
#if IS_SIM
using HParticle = HParticleCandSim;
#else
using HParticle = HParticleCand;
#endif

#define SIG 0
#define BG 1
#define PLATES_NUMBER 15


#endif



