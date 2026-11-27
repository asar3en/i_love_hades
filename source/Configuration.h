#ifndef _CONFIGURATION_
#define _CONFIGURATION_


//SETTINGS CHECK BEFORE EVERY RUN
#define PARTICLE_PAIR_TYPE_TO_CONSIDER 0 // 0 - p-p, 1 - d-d, 2 - p-d

#define IS_SIM 1 //1 - current run is using SIM filelist, 0 - real data

//IS_SIM HAS TO BE 1
#define USE_KINE 1 //0 - HGeantKine is ommited, 1 - HGeantKine is being calculated alongside for each HParticleCandSim, 2 - loops over HGeantKine tracks exclusively and ignores HParticleCandSim


#define FLAGS_NUMBER 6 //how many different flags you fill out in ILH::Analysis::m_InsertIntoHist

#define CENTRALITY_CLASSES_NUMBER 3 //1 - 0-40 centralities into same array, anything more than 1 is described in constructor
//you can change it, but you have to play around with AnalysisWrapper.cc putting stuff into centrality bins


//Switching this to 1 probably doesn't work anymore
//if it does get ready for everything to calculate 10x longer
#define USE_WIRES 0 //1 - enables simulations to guess which mdc wires were hit


#define MIX_SIZE 15 //how many events are thrown into buffer before mixing, higher = more pair, longer compute



#endif
