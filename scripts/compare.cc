#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"

void compare() {
    TFile* f = new TFile("../root_files/proton_nice.root", "open");

    TCanvas *can1 = new TCanvas("c1", "Proton - Deuteron Correlation Function", 1200, 800);

    TH1D* c0 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 0");
    TH1D* c1 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 1");
    TH1D* c2 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 2");
    //TH1D* c3 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 3");
    //TH1D* c4 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 4");
    //* c5 = (TH1D*) f->Get<TH1D>("Corr Function CENT:0 FLAG: 5");


    TLegend *leg = new TLegend(0.7, 0.7, 0.9, 0.9);
    leg->AddEntry(c0, "raw", "p");  // "l" = line
    leg->AddEntry(c1, "mdc wires", "p");
    leg->AddEntry(c2, "kąty od Marii", "p");
   // leg->AddEntry(c3, "DeltaPhi: 16 DeltaTheta: 6", "p");
   // leg->AddEntry(c4, "DeltaPhi: 14 DeltaTheta: 7", "p");
//leg->AddEntry(c5, "DeltaPhi: 16 DeltaTheta: 8", "p");

    c1->SetMarkerStyle(118);
    c1->SetMarkerColor(kViolet-1);

    c2->SetMarkerStyle(78);
    c2->SetMarkerColor(kOrange+7);

   // c3->SetMarkerStyle(20);
//c3->SetMarkerColor(kAzure+7);

   // c4->SetMarkerStyle(47);
   // c4->SetMarkerColor(kPink+7);

//c5->SetMarkerStyle(34);
//c5->SetMarkerColor(kCyan-4);
    gStyle->SetOptStat(0);

    c2->SetTitle("Proton - Deuteron Correlation Function, no angle cuts");
    c2->GetXaxis()->SetTitle("k* (MeV / c)");
    c2->GetYaxis()->SetTitle("C(k*)");

    c0->SetMarkerSize(3);
    c1->SetMarkerSize(2.5);
    c2->SetMarkerSize(2.5);
  //  c3->SetMarkerSize(2.5);
//c4->SetMarkerSize(2.5);
 //   c5->SetMarkerSize(2.5);

   // c5->Draw();
   // c3->Draw("SAME");
   // c4->Draw("SAME");
    c2->Draw();
    c1->Draw("SAME");
    c0->Draw("SAME");

    leg->Draw("SAME");

     // --- Add subtle dotted lines ---
    double ymin = c2->GetMinimum();
    double ymax = c2->GetMaximum();
    double xmin = c2->GetXaxis()->GetXmin();
    double xmax = c2->GetXaxis()->GetXmax();

    /*// Vertical line at x=20
    TLine *lineX = new TLine(20, ymin, 20, ymax);
    lineX->SetLineColor(kGray+2);   // subtle gray
    lineX->SetLineStyle(2);         // dashed/dotted
    lineX->SetLineWidth(1);
    lineX->Draw("SAME");*/

    can1->Update();  // make sure the pad has updated the drawn range

    // Get visible x-axis limits from the pad
    double xmin_drawn = can1->GetUxmin();
    double xmax_drawn = can1->GetUxmax();

    // Horizontal line at y=1, but only in the visible range
    TLine *lineY = new TLine(xmin_drawn, 1, xmax_drawn, 1);
    lineY->SetLineColor(kGray+2);
    lineY->SetLineStyle(2);
    lineY->SetLineWidth(1);
    lineY->Draw("SAME");
}