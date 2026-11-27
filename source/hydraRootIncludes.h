#ifndef _HYDRA_ROOT_INCLUDES_
#define _HYDRA_ROOT_INCLUDES_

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

//has to be 1 if using kine too
#define IS_SIM 1

//probably want to use 1 on both of these if using kine
#define USE_KINE 1
#define USE_KINE_FULL 1 //loops through kine objects themselves instead of hpartcilecands

#define FLAGS_NUMBER 6 //number of individual flags that will be analyzed// 0 - not a simulation
#define USE_WIRES 0 // 0 - do not use mdc wires, if turned on, code in analysis.cc needs to be adjusted AND it will take forever to compute so fewer files/job

#define MIX_SIZE 15

#if IS_SIM
using HParticle = HParticleCandSim;
#else
using HParticle = HParticleCand;
#endif


#endif



