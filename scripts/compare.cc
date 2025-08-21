#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"

void compare() {
    TFile* f = new TFile("../root_files/output_d_bad.root", "open");

    TCanvas *can1 = new TCanvas("c1", "Deuteron (+ proton) - Deuteron (+Proton) Correlation Function", 1200, 800);

    TH1D* c0 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 0");
    TH1D* c1 = (TH1D*) f->Get<TH1D>("Corr Function CENT:1 FLAG: 0");
    TH1D* c2 = (TH1D*) f->Get<TH1D>("Corr Function CENT:2 FLAG: 0");


    TLegend *leg = new TLegend(0.7, 0.7, 0.9, 0.9);
    leg->AddEntry(c0, "Centrality: 0-10%", "p");  // "l" = line
    leg->AddEntry(c1, "Centrality: 10-20%", "p");
    leg->AddEntry(c2, "Centrality: 20-40%", "p");

    c1->SetMarkerStyle(118);
    c1->SetMarkerColor(kViolet-1);

    c2->SetMarkerStyle(78);
    c2->SetMarkerColor(kOrange+7);
    gStyle->SetOptStat(0);

    c2->SetTitle("Deuteron (+ proton) - Deuteron (+Proton) Correlation Function no cuts");
    c2->GetXaxis()->SetTitle("k* (MeV)");
    c2->GetYaxis()->SetTitle("C(k*)");

    c0->SetMarkerSize(3);
    c1->SetMarkerSize(2.5);
    c2->SetMarkerSize(2.5);

    c2->Draw();
    c1->Draw("SAME");
    c0->Draw("SAME");

    leg->Draw("SAME");

     // --- Add subtle dotted lines ---
    double ymin = c2->GetMinimum();
    double ymax = c2->GetMaximum();
    double xmin = c2->GetXaxis()->GetXmin();
    double xmax = c2->GetXaxis()->GetXmax();

    // Vertical line at x=20
    TLine *lineX = new TLine(20, ymin, 20, ymax);
    lineX->SetLineColor(kGray+2);   // subtle gray
    lineX->SetLineStyle(2);         // dashed/dotted
    lineX->SetLineWidth(1);
    lineX->Draw("SAME");

    // Horizontal line at y=1
    TLine *lineY = new TLine(xmin, 1, xmax, 1);
    lineY->SetLineColor(kGray+2);
    lineY->SetLineStyle(2);
    lineY->SetLineWidth(1);
    lineY->Draw("SAME");

    can1->Update();
}