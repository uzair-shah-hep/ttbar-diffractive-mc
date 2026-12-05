#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"

#include <iostream>
#include <algorithm>
#include <cmath>

void plot_1D(
    const char* gammaFile = "output/ap_ttbar_atlas.root",
    const char* pomeronFile = "output/Xp_PomSet_05_ttbar.root"
) {
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetTitleFontSize(0.045);

    TFile *fGamma = TFile::Open(gammaFile, "READ");
    TFile *fPom   = TFile::Open(pomeronFile, "READ");

    TTree *tGamma = (TTree*)fGamma->Get("tree");
    TTree *tPom   = (TTree*)fPom->Get("tree");

    gSystem->mkdir("comparison_plots", kTRUE);

    std::cout << "Gamma events: " << tGamma->GetEntries() << std::endl;
    std::cout << "Pomeron events: " << tPom->GetEntries() << std::endl;

    const int colorGamma = kBlue + 1;
    const int colorPom   = kRed + 1;

    // Shape Comparison
    auto Plot1D = [&](const char* expression, const char* cutExpr,
            const char* name, const char* title,
            const char* xLabel, int bins, double xmin, double xmax) {

        TH1D *hG = new TH1D(TString(name) + "_gamma", title, bins, xmin, xmax);
        hG->GetXaxis()->SetTitle(xLabel);
        hG->GetYaxis()->SetTitle("Normalized events");
        hG->SetLineColor(colorGamma);
        hG->SetLineWidth(3);
        hG->Sumw2();

        TH1D *hP = new TH1D(TString(name) + "_pomeron", title, bins, xmin, xmax);
        hP->GetXaxis()->SetTitle(xLabel);
        hP->GetYaxis()->SetTitle("Normalized events");
        hP->SetLineColor(colorPom);
        hP->SetLineWidth(3);
        hP->Sumw2();

        tGamma->Draw(TString(expression) + " >> " + hG->GetName(), cutExpr, "goff");
        tPom->Draw(TString(expression) + " >> " + hP->GetName(), cutExpr, "goff");

        if (hG->Integral() > 0.0) hG->Scale(1.0 / hG->Integral());
        if (hP->Integral() > 0.0) hP->Scale(1.0 / hP->Integral());

        double maxY = std::max(hG->GetMaximum(), hP->GetMaximum());
        hG->GetYaxis()->SetRangeUser(0.0, maxY > 0.0 ? maxY * 1.35 : 1.0);

        TCanvas *c = new TCanvas(TString(name) + "_canvas", title, 900, 700);

        hG->SetTitle(title);
        hG->Draw("HIST");
        hP->Draw("HIST SAME");

        TLegend *leg = new TLegend(0.58, 0.75, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(hG, "#gamma+p #rightarrow t#bar{t}", "l");
        leg->AddEntry(hP, "IP+p #rightarrow t#bar{t}", "l");
        leg->Draw();

        c->SaveAs(TString("comparison_plots/") + name + ".png");
        c->SaveAs(TString("comparison_plots/") + name + ".pdf");

        delete c;
        delete hG;
        delete hP;
    };
    
    const char* cut = " xi >= 0";

    // --- DIFFRACTIVE & LIGHT-CONE VARIABLES ---
    DrawShape1D("xi",      cut, "xi",              "Proton #xi",          "#xi",             50, 0.0,    0.99);
    DrawShape1D("absT",    cut, "absT",            "Four-momentum |t|",   "|t| [GeV^{2}]",   50, 0.0,    1.0);
    DrawShape1D("ptp",     cut, "pt_proton",       "Proton p_{T}",        "p_{T} [GeV]",     50, 0.0,    2.0);
    DrawShape1D("betaGen", cut, "beta",            "Generator #beta",     "#beta_{gen}",     50, 0.0,    1.0);
    DrawShape1D("lcp",     cut, "lightcone_plus",  "Light-cone E + p_{z}", "E + p_{z} [GeV]", 50, 0.0, 3000.0);
    DrawShape1D("lcm",     cut, "lightcone_minus", "Light-cone E - p_{z}", "E - p_{z} [GeV]", 50, 0.0, 3000.0);

    std::cout << "\nAll 1D comparison plots saved in comparison_plots/\n";

    fGamma->Close();
    fPom->Close();
}
