#include "TFile.h"
#include "TH2D.h"

#define PARTICLE_TYPES_NUMBER 1
#define CENTRALITY_CLASSES_NUMBER 3

void pretty_corr_funs() {
    const char* particleNames[3] = {"Protons", "Deuterons", "Protons-Deuterons"};

    TFile* f = new TFile("../root_files/full_d.root", "open");

    TFile* output = new TFile("../root_files/output_d_bad.root", "recreate");
    for(int part = 0; part < PARTICLE_TYPES_NUMBER; part++)
        for(int cent = 0; cent < CENTRALITY_CLASSES_NUMBER; cent++) {
            TString nameSig = TString::Format("%s_flagFill_divided_%d", particleNames[part], cent);
            TH2D* flagFillDivided = f->Get<TH2D>(nameSig);

            for(int flag = 0; flag < 2; flag++) {
                TString nameSigDir = TString::Format("%d_%s_cent_%d", flag, particleNames[part], cent);
                f->cd(nameSigDir);

                TH1D* sig = (TH1D*)gDirectory->Get<TH1D>("qinv_pair_signal");
                TH1D* bg = (TH1D*)gDirectory->Get<TH1D>("qinv_pair_signal_BG");


                TString nameSig = TString::Format("Corr Function CENT:%d FLAG: %d", cent,flag);
                TH1D* proj_flag = (TH1D*)sig->Clone(nameSig);
                proj_flag->Divide(sig, bg, 1.0, 1.0, "B");

                proj_flag->Rebin(4);
                proj_flag->SetMarkerStyle(43);
                proj_flag->SetMarkerColor(kSpring+4);
                proj_flag->SetMarkerSize(3);
                proj_flag->GetYaxis()->SetRangeUser(0,2);
                proj_flag->GetXaxis()->SetRangeUser(0,300);
                proj_flag->Scale(1.0/proj_flag->GetBinContent(50));

                output->cd();
                proj_flag->SetDirectory(output);
                proj_flag->Write();
            }
        }



    output->Close();
    f->Close();
}