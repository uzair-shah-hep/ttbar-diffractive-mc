// Usage:
// root -l -b -q 'plot_ttbar_final.cpp("ap_ttbar_atlas_QEDByQ_off1.root", "Xp_PomSet_05_ttbar1.root", "abcd.pdf")'

#include <iostream>
#include <algorithm>
#include <cmath>
#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TString.h>

namespace {

void Draw1D(const char* cname, TH1F* hG, double scaleG, TH1F* hP, double scaleP,
            bool logY = false, double yMin = -999.0, double yMax = -999.0) {
    auto* c = new TCanvas(cname, hG->GetTitle(), 850, 650);
    if (logY) c->SetLogy();

    hG->SetLineColor(kBlue + 1);
    hP->SetLineColor(kRed + 1);
    hG->SetLineWidth(2);
    hP->SetLineWidth(2);

    hG->Scale(scaleG);
    hP->Scale(scaleP);

    double maxY = std::max(hG->GetMaximum(), hP->GetMaximum());

    if (logY) {
        double effectiveMin = (yMin != -999.0) ? yMin : 1e-6;
        double effectiveMax = (yMax != -999.0) ? yMax : (maxY > 0.0 ? maxY * 20.0 : 1.0);
        hG->GetYaxis()->SetRangeUser(effectiveMin, effectiveMax);
    } else {
        double effectiveMin = (yMin != -999.0) ? yMin : 0.0;
        double effectiveMax = (yMax != -999.0) ? yMax : (maxY > 0.0 ? maxY * 1.35 : 1.0);
        hG->GetYaxis()->SetRangeUser(effectiveMin, effectiveMax);
    }

    hG->Draw("HIST");
    hP->Draw("HIST SAME");

    auto* leg = new TLegend(0.60, 0.75, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(hG, "#gamma+p #rightarrow t#bar{t}", "l");
    leg->AddEntry(hP, "IP+p #rightarrow t#bar{t}", "l");
    leg->Draw();
}

void Draw2D(const char* cname, TH2F* hG, double scaleG, TH2F* hP, double scaleP) {
    auto* c = new TCanvas(cname, hG->GetTitle(), 850, 650);

    hG->SetMarkerColor(kBlack);
    hG->SetMarkerStyle(6);
    hG->SetMarkerSize(0.6);
    hG->SetFillColor(kBlack);

    hP->SetMarkerColor(kRed + 1);
    hP->SetMarkerStyle(6);
    hP->SetMarkerSize(0.6);
    hP->SetFillColor(kRed + 1);

    hG->Scale(scaleG);
    hP->Scale(scaleP);

    hG->Draw("BOX");
    hP->Draw("Box SAME");

    auto* leg = new TLegend(0.60, 0.75, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(hG, "#gamma+p #rightarrow t#bar{t}", "f");
    leg->AddEntry(hP, "IP+p #rightarrow t#bar{t}", "f");
    leg->Draw();
}

} // namespace

void plot_ttbar(
    const char* fileGamma = "ap_ttbar_atlas.root",
    const char* filePom   = "Xp_PomSet_05_ttbar.root",
    const char* outPdf    = "1D_2D_plots.pdf"
) {
    gStyle->SetOptStat(0);
    TH1::SetDefaultSumw2(kTRUE);

    TFile* fG = TFile::Open(fileGamma, "READ");
    TFile* fP = TFile::Open(filePom, "READ");
    if (!fG || fG->IsZombie() || !fP || fP->IsZombie()) {
        std::cerr << "ERROR: Cannot open input files.\n";
        return;
    }

    auto* tG = (TTree*)fG->Get("tree");
    auto* tP = (TTree*)fP->Get("tree");

    // 1D histograms: Diffractive & proton observables
    auto* hG_xi      = new TH1F("hG_xi",      "Proton #xi;#xi;#sigma [fb]", 100, 0.0, 0.5);
    auto* hP_xi      = new TH1F("hP_xi",      "Proton #xi;#xi;#sigma [fb]", 100, 0.0, 0.5);
    auto* hG_ptp     = new TH1F("hG_ptp",     "+z proton p_{T};p_{T}(p) [GeV];#sigma [fb]", 100, 0.0, 1.5);
    auto* hP_ptp     = new TH1F("hP_ptp",     "+z proton p_{T};p_{T}(p) [GeV];#sigma [fb]", 100, 0.0, 1.5);
    auto* hG_absT    = new TH1F("hG_absT",    "Four-momentum transfer;|t| [GeV^{2}];#sigma [fb]", 100, 0.0, 1.5);
    auto* hP_absT    = new TH1F("hP_absT",    "Four-momentum transfer;|t| [GeV^{2}];#sigma [fb]", 100, 0.0, 1.5);
    auto* hG_betaGen = new TH1F("hG_betaGen", "Generator #beta;#beta_{gen};#sigma [fb]",       100, 0.0, 1.0);
    auto* hP_betaGen = new TH1F("hP_betaGen", "Generator #beta;#beta_{gen};#sigma [fb]",       100, 0.0, 1.0);

    // 1D histograms: t-tbar kinematics
    auto* hG_mTT     = new TH1F("hG_mTT",     "t#bar{t} invariant mass;m(t#bar{t}) [GeV];#sigma [fb]", 80, 300.0, 1800.0);
    auto* hP_mTT     = new TH1F("hP_mTT",     "t#bar{t} invariant mass;m(t#bar{t}) [GeV];#sigma [fb]", 80, 300.0, 1800.0);
    auto* hG_ptTT    = new TH1F("hG_ptTT",    "t#bar{t} transverse mom.;p_{T}(t#bar{t}) [GeV];#sigma [fb]", 80, 0.0, 200.0);
    auto* hP_ptTT    = new TH1F("hP_ptTT",    "t#bar{t} transverse mom.;p_{T}(t#bar{t}) [GeV];#sigma [fb]", 80, 0.0, 200.0);
    auto* hG_yTT     = new TH1F("hG_yTT",     "t#bar{t} rapidity;y(t#bar{t});#sigma [fb]",      80, -4.0, 4.0);
    auto* hP_yTT     = new TH1F("hP_yTT",     "t#bar{t} rapidity;y(t#bar{t});#sigma [fb]",      80, -4.0, 4.0);
    auto* hG_dyTop   = new TH1F("hG_dyTop",   "Top rapidity diff.;|#Delta y(t,#bar{t})|;#sigma [fb]", 60, 0.0, 5.0);
    auto* hP_dyTop   = new TH1F("hP_dyTop",   "Top rapidity diff.;|#Delta y(t,#bar{t})|;#sigma [fb]", 60, 0.0, 5.0);

    // 1D histograms: Top & W reconstruction
    auto* hG_mTopH   = new TH1F("hG_mTopH",   "Hadronic top mass;m(jjb) [GeV];#sigma [fb]",     80, 80.0, 320.0);
    auto* hP_mTopH   = new TH1F("hP_mTopH",   "Hadronic top mass;m(jjb) [GeV];#sigma [fb]",     80, 80.0, 320.0);
    auto* hG_mTopL   = new TH1F("hG_mTopL",   "Leptonic top mass;m(l#nub) [GeV];#sigma [fb]",    80, 80.0, 320.0);
    auto* hP_mTopL   = new TH1F("hP_mTopL",   "Leptonic top mass;m(l#nub) [GeV];#sigma [fb]",    80, 80.0, 320.0);
    auto* hG_mWHad   = new TH1F("hG_mWHad",   "Hadronic W mass;m(jj) [GeV];#sigma [fb]",        80, 30.0, 190.0);
    auto* hP_mWHad   = new TH1F("hP_mWHad",   "Hadronic W mass;m(jj) [GeV];#sigma [fb]",        80, 30.0, 190.0);
    auto* hG_chi2    = new TH1F("hG_chi2",    "Top fit #chi^{2};#chi^{2}_{top};#sigma [fb]",   100, 0.0, 50.0);
    auto* hP_chi2    = new TH1F("hP_chi2",    "Top fit #chi^{2};#chi^{2}_{top};#sigma [fb]",   100, 0.0, 50.0);

    // 1D histograms: Topology, lepton/top pT & light-cone variables
    auto* hG_nJets   = new TH1F("hG_nJets",   "Jet multiplicity;N_{jets};#sigma [fb]",          12, 0.0, 12.0);
    auto* hP_nJets   = new TH1F("hP_nJets",   "Jet multiplicity;N_{jets};#sigma [fb]",          12, 0.0, 12.0);
    auto* hG_nBJets  = new TH1F("hG_nBJets",  "b-jet multiplicity;N_{b-jets};#sigma [fb]",       8, 0.0, 8.0);
    auto* hP_nBJets  = new TH1F("hP_nBJets",  "b-jet multiplicity;N_{b-jets};#sigma [fb]",       8, 0.0, 8.0);
    auto* hG_ptLep   = new TH1F("hG_ptLep",   "Lepton p_{T};p_{T}(l) [GeV];#sigma [fb]",        80, 0.0, 250.0);
    auto* hP_ptLep   = new TH1F("hP_ptLep",   "Lepton p_{T};p_{T}(l) [GeV];#sigma [fb]",        80, 0.0, 250.0);
    auto* hG_ptTopH  = new TH1F("hG_ptTopH",  "Hadronic top p_{T};p_{T}(t_{had}) [GeV];#sigma [fb]", 80, 0.0, 500.0);
    auto* hP_ptTopH  = new TH1F("hP_ptTopH",  "Hadronic top p_{T};p_{T}(t_{had}) [GeV];#sigma [fb]", 80, 0.0, 500.0);
    auto* hG_ptTopL  = new TH1F("hG_ptTopL",  "Leptonic top p_{T};p_{T}(t_{lep}) [GeV];#sigma [fb]", 80, 0.0, 500.0);
    auto* hP_ptTopL  = new TH1F("hP_ptTopL",  "Leptonic top p_{T};p_{T}(t_{lep}) [GeV];#sigma [fb]", 80, 0.0, 500.0);
    auto* hG_lcp     = new TH1F("hG_lcp",     "Light-cone E + p_{z};E + p_{z} [GeV];#sigma [fb]", 80, 0.0, 3000.0);
    auto* hP_lcp     = new TH1F("hP_lcp",     "Light-cone E + p_{z};E + p_{z} [GeV];#sigma [fb]", 80, 0.0, 3000.0);
    auto* hG_lcm     = new TH1F("hG_lcm",     "Light-cone E - p_{z};E - p_{z} [GeV];#sigma [fb]", 80, 0.0, 3000.0);
    auto* hP_lcm     = new TH1F("hP_lcm",     "Light-cone E - p_{z};E - p_{z} [GeV];#sigma [fb]", 80, 0.0, 3000.0);

    // 2D histograms: Correlations
    auto* h2G_ptp_xi   = new TH2F("h2G_ptp_xi",   "p_{T}(p) vs #xi;#xi;p_{T}(p) [GeV]",          80, 0.01, 0.20, 80, 0.0, 2.5);
    auto* h2P_ptp_xi   = new TH2F("h2P_ptp_xi",   "p_{T}(p) vs #xi;#xi;p_{T}(p) [GeV]",          80, 0.01, 0.20, 80, 0.0, 2.5);
    auto* h2G_absT_xi  = new TH2F("h2G_absT_xi",  "|t| vs #xi;#xi;|t| [GeV^{2}]",                  80, 0.01, 0.20, 80, 0.0, 1.5);
    auto* h2P_absT_xi  = new TH2F("h2P_absT_xi",  "|t| vs #xi;#xi;|t| [GeV^{2}]",                  80, 0.01, 0.20, 80, 0.0, 1.5);
    auto* h2G_mtt_xi   = new TH2F("h2G_mtt_xi",   "m(t#bar{t}) vs #xi;#xi;m(t#bar{t}) [GeV]",    80, 0.01, 0.20, 80, 300.0, 1800.0);
    auto* h2P_mtt_xi   = new TH2F("h2P_mtt_xi",   "m(t#bar{t}) vs #xi;#xi;m(t#bar{t}) [GeV]",    80, 0.01, 0.20, 80, 300.0, 1800.0);
    auto* h2G_mtt_absT = new TH2F("h2G_mtt_absT", "m(t#bar{t}) vs |t|;|t| [GeV^{2}];m(t#bar{t}) [GeV]", 80, 0.0, 1.5, 80, 300.0, 1800.0);
    auto* h2P_mtt_absT = new TH2F("h2P_mtt_absT", "m(t#bar{t}) vs |t|;|t| [GeV^{2}];m(t#bar{t}) [GeV]", 80, 0.0, 1.5, 80, 300.0, 1800.0);
    auto* h2G_pt_mtt   = new TH2F("h2G_pt_mtt",   "p_{T}(t#bar{t}) vs m(t#bar{t});m(t#bar{t}) [GeV];p_{T}(t#bar{t}) [GeV]", 80, 300.0, 1800.0, 80, 0.0, 200.0);
    auto* h2P_pt_mtt   = new TH2F("h2P_pt_mtt",   "p_{T}(t#bar{t}) vs m(t#bar{t});m(t#bar{t}) [GeV];p_{T}(t#bar{t}) [GeV]", 80, 300.0, 1800.0, 80, 0.0, 200.0);
    auto* h2G_mtop     = new TH2F("h2G_mtop",     "m_{t}^{lep} vs m_{t}^{had};m(jjb) [GeV];m(l#nub) [GeV]", 80, 80.0, 320.0, 80, 80.0, 320.0);
    auto* h2P_mtop     = new TH2F("h2P_mtop",     "m_{t}^{lep} vs m_{t}^{had};m(jjb) [GeV];m(l#nub) [GeV]", 80, 80.0, 320.0, 80, 80.0, 320.0);
    auto* h2G_nj_mtt   = new TH2F("h2G_nj_mtt",   "m(t#bar{t}) vs N_{jets};N_{jets};m(t#bar{t}) [GeV]", 12, 0.0, 12.0, 80, 300.0, 1800.0);
    auto* h2P_nj_mtt   = new TH2F("h2P_nj_mtt",   "m(t#bar{t}) vs N_{jets};N_{jets};m(t#bar{t}) [GeV]", 12, 0.0, 12.0, 80, 300.0, 1800.0);

    // Tree variables
    int side = 0, nJets = 0, nBJets = 0;
    float xi = -1.f, ptp = -1.f, absT = -1.f, betaGen = -1.f;
    float lcp = -1.f, lcm = -1.f, chi2Top = -1.f;
    float mWHad = -1.f, mTop_had = -1.f, mTop_lep = -1.f;
    float m_ttbar = -1.f, pt_ttbar = -1.f, y_ttbar = -99.f, deltaY_top = -1.f;
    float pt_lep = -1.f, ptTop_had = -1.f, ptTop_lep = -1.f;
    double weight = 0.0;

    auto BindTree = [&](TTree* t) {
        t->SetBranchAddress("xi", &xi);
        t->SetBranchAddress("side", &side);
        t->SetBranchAddress("nJets", &nJets);
        t->SetBranchAddress("nBJets", &nBJets);
        t->SetBranchAddress("mWHad", &mWHad);
        t->SetBranchAddress("mTop_lep", &mTop_lep);
        t->SetBranchAddress("mTop_had", &mTop_had);
        t->SetBranchAddress("weight", &weight);
        t->SetBranchAddress("ptp", &ptp);
        t->SetBranchAddress("absT", &absT);
        t->SetBranchAddress("betaGen", &betaGen);
        t->SetBranchAddress("lcp", &lcp);
        t->SetBranchAddress("lcm", &lcm);
        t->SetBranchAddress("chi2Top", &chi2Top);
        t->SetBranchAddress("m_ttbar", &m_ttbar);
        t->SetBranchAddress("pt_ttbar", &pt_ttbar);
        t->SetBranchAddress("y_ttbar", &y_ttbar);
        t->SetBranchAddress("deltaY_top", &deltaY_top);
        t->SetBranchAddress("pt_lep", &pt_lep);
        t->SetBranchAddress("ptTop_had", &ptTop_had);
        t->SetBranchAddress("ptTop_lep", &ptTop_lep);
    };

    auto FillSample = [&](TTree* t, double& scaleOut,
                          TH1F* h_xi, TH1F* h_ptp, TH1F* h_absT, TH1F* h_betaGen,
                          TH1F* h_mTT, TH1F* h_ptTT, TH1F* h_yTT, TH1F* h_dyTop,
                          TH1F* h_mTopH, TH1F* h_mTopL, TH1F* h_mWHad, TH1F* h_chi2,
                          TH1F* h_nJets, TH1F* h_nBJets, TH1F* h_ptLep, TH1F* h_ptTopH, TH1F* h_ptTopL,
                          TH1F* h_lcp, TH1F* h_lcm,
                          TH2F* h2_ptp_xi, TH2F* h2_absT_xi, TH2F* h2_mtt_xi, TH2F* h2_mtt_absT,
                          TH2F* h2_pt_mtt, TH2F* h2_mtop, TH2F* h2_nj_mtt) {
        scaleOut = 1.0;
        for (Long64_t i = 0; i < t->GetEntries(); ++i) {
            t->GetEntry(i);
            if (i == 0 && weight > 0.0) scaleOut = weight;
            if (side != -1) continue;

            h_xi->Fill(xi);
            if (ptp >= 0.0f) {
                h_ptp->Fill(ptp);
                h2_ptp_xi->Fill(xi, ptp);
            }
            if (absT >= 0.0f) {
                h_absT->Fill(absT);
                h2_absT_xi->Fill(xi, absT);
            }
            if (betaGen >= 0.0f) h_betaGen->Fill(betaGen);

            h_nJets->Fill(nJets);
            h_nBJets->Fill(nBJets);
            if (pt_lep >= 0.0f) h_ptLep->Fill(pt_lep);
            if (ptTop_had >= 0.0f) h_ptTopH->Fill(ptTop_had);
            if (ptTop_lep >= 0.0f) h_ptTopL->Fill(ptTop_lep);
            if (lcp >= 0.0f) h_lcp->Fill(lcp);
            if (lcm >= 0.0f) h_lcm->Fill(lcm);

            if (chi2Top >= 0.0f && m_ttbar > 0.0f) {
                h_mTT->Fill(m_ttbar);
                h_ptTT->Fill(pt_ttbar);
                h_yTT->Fill(y_ttbar);
                h_dyTop->Fill(deltaY_top);
                h_mTopH->Fill(mTop_had);
                h_mTopL->Fill(mTop_lep);
                h_mWHad->Fill(mWHad);
                h_chi2->Fill(chi2Top);

                h2_mtt_xi->Fill(xi, m_ttbar);
                if (absT >= 0.0f) h2_mtt_absT->Fill(absT, m_ttbar);
                h2_pt_mtt->Fill(m_ttbar, pt_ttbar);
                if (mTop_had > 0.0f && mTop_lep > 0.0f) h2_mtop->Fill(mTop_had, mTop_lep);
                h2_nj_mtt->Fill(nJets, m_ttbar);
            }
        }
    };

    double scaleG = 1.0, scaleP = 1.0;
    BindTree(tG);
    FillSample(tG, scaleG, hG_xi, hG_ptp, hG_absT, hG_betaGen,
               hG_mTT, hG_ptTT, hG_yTT, hG_dyTop, hG_mTopH, hG_mTopL, hG_mWHad, hG_chi2,
               hG_nJets, hG_nBJets, hG_ptLep, hG_ptTopH, hG_ptTopL, hG_lcp, hG_lcm,
               h2G_ptp_xi, h2G_absT_xi, h2G_mtt_xi, h2G_mtt_absT, h2G_pt_mtt, h2G_mtop, h2G_nj_mtt);

    BindTree(tP);
    FillSample(tP, scaleP, hP_xi, hP_ptp, hP_absT, hP_betaGen,
               hP_mTT, hP_ptTT, hP_yTT, hP_dyTop, hP_mTopH, hP_mTopL, hP_mWHad, hP_chi2,
               hP_nJets, hP_nBJets, hP_ptLep, hP_ptTopH, hP_ptTopL, hP_lcp, hP_lcm,
               h2P_ptp_xi, h2P_absT_xi, h2P_mtt_xi, h2P_mtt_absT, h2P_pt_mtt, h2P_mtop, h2P_nj_mtt);

    // Draw 1D histograms
    Draw1D("c_xi",      hG_xi,      scaleG, hP_xi,      scaleP, true);
    Draw1D("c_ptp",     hG_ptp,     scaleG, hP_ptp,     scaleP, true);
    Draw1D("c_absT",    hG_absT,    scaleG, hP_absT,    scaleP, true);
    Draw1D("c_betaGen", hG_betaGen, scaleG, hP_betaGen, scaleP, false);

    Draw1D("c_mTT",     hG_mTT,     scaleG, hP_mTT,     scaleP, true);
    Draw1D("c_ptTT",    hG_ptTT,    scaleG, hP_ptTT,    scaleP, true);
    Draw1D("c_yTT",     hG_yTT,     scaleG, hP_yTT,     scaleP, true);
    Draw1D("c_dyTop",   hG_dyTop,   scaleG, hP_dyTop,   scaleP, true);

    Draw1D("c_mTopH",   hG_mTopH,   scaleG, hP_mTopH,   scaleP, false);
    Draw1D("c_mTopL",   hG_mTopL,   scaleG, hP_mTopL,   scaleP, false);
    Draw1D("c_mWHad",   hG_mWHad,   scaleG, hP_mWHad,   scaleP, false);
    Draw1D("c_chi2",    hG_chi2,    scaleG, hP_chi2,    scaleP, true);

    Draw1D("c_nJets",   hG_nJets,   scaleG, hP_nJets,   scaleP, false);
    Draw1D("c_nBJets",  hG_nBJets,  scaleG, hP_nBJets,  scaleP, false);
    Draw1D("c_ptLep",   hG_ptLep,   scaleG, hP_ptLep,   scaleP, true);
    Draw1D("c_ptTopH",  hG_ptTopH,  scaleG, hP_ptTopH,  scaleP, true);
    Draw1D("c_ptTopL",  hG_ptTopL,  scaleG, hP_ptTopL,  scaleP, true);
    Draw1D("c_lcp",     hG_lcp,     scaleG, hP_lcp,     scaleP, true);
    Draw1D("c_lcm",     hG_lcm,     scaleG, hP_lcm,     scaleP, true);

    // Draw 2D histograms
    Draw2D("c2_ptp_xi",   h2G_ptp_xi,   scaleG, h2P_ptp_xi,   scaleP);
    Draw2D("c2_absT_xi",  h2G_absT_xi,  scaleG, h2P_absT_xi,  scaleP);
    Draw2D("c2_mtt_xi",   h2G_mtt_xi,   scaleG, h2P_mtt_xi,   scaleP);
    Draw2D("c2_mtt_absT", h2G_mtt_absT, scaleG, h2P_mtt_absT, scaleP);
    Draw2D("c2_pt_mtt",   h2G_pt_mtt,   scaleG, h2P_pt_mtt,   scaleP);
    Draw2D("c2_mtop",     h2G_mtop,     scaleG, h2P_mtop,     scaleP);
    Draw2D("c2_nj_mtt",   h2G_nj_mtt,   scaleG, h2P_nj_mtt,   scaleP);

    // Save all canvases to PDF
    TString pdfOpen  = TString(outPdf) + "[";
    TString pdfClose = TString(outPdf) + "]";
    auto* list = gROOT->GetListOfCanvases();
    for (int i = 0; i < list->GetSize(); ++i) {
        auto* c = (TCanvas*)list->At(i);
        if (i == 0) c->Print(pdfOpen);
        c->Print(outPdf);
        if (i == list->GetSize() - 1) c->Print(pdfClose);
    }
}
