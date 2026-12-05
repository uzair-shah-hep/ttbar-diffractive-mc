/*
 * root -l 'analyze_ttbar_1.cpp("input.root", "output.root")'
 */

#ifdef __CLING__
R__LOAD_LIBRARY(/home/shah/app/Delphes-3.5.1/lib/libDelphes.so)
#include "classes/DelphesClasses.h"
#include "external/ExRootAnalysis/ExRootTreeReader.h"
#include "TLorentzVector.h"
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include <vector>
#include <algorithm>
#include <cmath>
#endif

namespace {
    const double kEbeam = 6500.0, kMW = 80.379, kMp = 0.938272, kMt = 172.5;
    const double kSigW = 10.0, kSigTh = 15.0, kSigTl = 20.0;
    double Sq(double x) { return x * x; }

    // Reconstruct neutrino solutions using the W mass constraint
    std::vector<TLorentzVector> NeutrinoSolutions(const TLorentzVector &lep, double metX, double metY) {
        const double metPt2 = metX*metX + metY*metY;
        const double muW = 0.5*kMW*kMW + lep.Px()*metX + lep.Py()*metY;
        const double a = lep.E()*lep.E() - lep.Pz()*lep.Pz();
        const double b = -2.0*muW*lep.Pz();
        const double c = lep.E()*lep.E()*metPt2 - muW*muW;

        const double discrim = b*b - 4.0*a*c;

        std::vector<double> pzSolution;
        if (discrim > 0.0) {
            pzSolution = {(-b + sqrt(discrim))/(2.0*a), (-b - sqrt(discrim))/(2.0*a)};
        } else {
            pzSolution = {-b/(2.0*a)};
        }

        std::vector<TLorentzVector> neutrinos;
        for (double pzNu : pzSolution) {
            TLorentzVector nu;
            nu.SetXYZM(metX, metY, pzNu, 0.0);
            neutrinos.push_back(nu);
        }
        return neutrinos;
    }

    // Choose the neutrino solution with the smallest absolute pz.
    TLorentzVector Neutrino(const std::vector<TLorentzVector> &nus) {
        if (nus.empty()) return TLorentzVector();
        if (nus.size() > 1 && std::fabs(nus[1].Pz()) < std::fabs(nus[0].Pz()))
            return nus[1];
        return nus[0];
    }

    // Count distinct W bosons with a charged-lepton daughter
    int NLeptonicW(TClonesArray *parts) {
        std::vector<int> wIdx;
        for (int i = 0; i < parts->GetEntriesFast(); ++i) {
            auto *p = (GenParticle*) parts->At(i);
            int absPID = std::abs(p->PID);
            if (absPID != 11 && absPID != 13 && absPID != 15) continue;
            if (p->M1 < 0) continue;

            auto *mother = (GenParticle*) parts->At(p->M1);
            if (std::abs(mother->PID) != 24) continue;

            bool seen = false;
            for (int w : wIdx) {
                if (w == p->M1) {
                    seen = true;
                    break;
                }
            }
            if (!seen) wIdx.push_back(p->M1);
        }
        return (int) wIdx.size();
    }

    struct TopFit {
        double chi2 = -1;
        double mtHad = -1;
        double mtLep = -1;
        double mWHad = -1;
        TLorentzVector topHad;
        TLorentzVector topLep;
    };

    // Find the best hadronic and leptonic top reconstruction using a chi2 fit
    TopFit FitTops(const TLorentzVector &lep, const std::vector<TLorentzVector> &neutrinos,
            const std::vector<TLorentzVector> &jets, const std::vector<bool> &isB) {

        TopFit bestFit;
        const int nJets = std::min<int>(jets.size(), 6);
        const int nBJets = std::count(isB.begin(), isB.begin() + nJets, true);

        for (int hadB = 0; hadB < nJets; ++hadB) {
            for (int lepB = 0; lepB < nJets; ++lepB) {
                if (hadB == lepB || (int)(isB[hadB] + isB[lepB]) < std::min(nBJets, 2)) continue;

                const TLorentzVector lepBSystem = lep + jets[lepB];
                for (int j1 = 0; j1 < nJets; ++j1) {
                    for (int j2 = j1 + 1; j2 < nJets; ++j2) {
                        if (j1 == hadB || j1 == lepB || j2 == hadB || j2 == lepB) continue;

                        const TLorentzVector wHad = jets[j1] + jets[j2];
                        const TLorentzVector topHad = wHad + jets[hadB];

                        for (const auto &nu : neutrinos) {
                            const TLorentzVector topLep = lepBSystem + nu;
                            const double mTopHad = topHad.M();
                            const double mTopLep = topLep.M();
                            const double mWHad = wHad.M();

                            const double chi2 = Sq((mWHad - kMW) / kSigW) + 
                                Sq((mTopHad - kMt) / kSigTh) + 
                                Sq((mTopLep - kMt) / kSigTl);

                            if (bestFit.chi2 < 0 || chi2 < bestFit.chi2)
                                bestFit = {chi2, mTopHad, mTopLep, mWHad, topHad, topLep};
                        }
                    }
                }
            }
        }
        return bestFit;
    }

    // Check whether a top quark is the last copy in the particle record
    bool IsLastTop(TClonesArray *parts, int i) {
        auto *p = (GenParticle *)parts->At(i);
        if (std::abs(p->PID) != 6) return false;
        for (int d : {p->D1, p->D2})
            if (d >= 0 && d < parts->GetEntriesFast() && ((GenParticle *)parts->At(d))->PID == p->PID) return false;
        return true;
    }
} // namespace

void analyze_ttbar_1(const char* inputFile, const char* outputFile, Long64_t maxEv = -1, bool bkg = false) {

    TChain chain("Delphes");
    chain.Add(inputFile);
    ExRootTreeReader *treeReader = new ExRootTreeReader(&chain);
    Long64_t nEntries = treeReader->GetEntries();
    
    if (maxEv > 0 && maxEv < nEntries) nEntries = maxEv;

    TClonesArray *branchParticle  = treeReader->UseBranch("Particle");
    TClonesArray *branchEvent     = treeReader->UseBranch("Event");
    TClonesArray *branchElectron  = treeReader->UseBranch("Electron");
    TClonesArray *branchMuon      = treeReader->UseBranch("Muon");
    TClonesArray *branchJet       = treeReader->UseBranch("Jet");
    TClonesArray *branchMissingET = treeReader->UseBranch("MissingET");

    double crossSectionFb = 0.0;
    treeReader->ReadEntry(0);
    if (branchEvent && branchEvent->GetEntriesFast() > 0) {
        HepMCEvent *event = (HepMCEvent*) branchEvent->At(0);
        if (event) crossSectionFb = event->CrossSection * 1000.0;
    }

    TFile *outFile = new TFile(outputFile, "RECREATE");

    TH1D *h_event = new TH1D("nevents", "events read;;events", 1, 0, 1);
    // --- CREATE TREE AND BRANCHES ---
    TTree *tree = new TTree("tree", "ttbar Analysis Tree");
    
    int ch = -1, nJets = 0, nBJets = 0, side = 0, nj30 = 0;
    float xi = -1, ptp = -1, absT = -1, betaGen = -1;
    float lcp = -1, lcm = -1, lcpNoNu = -1, lcmNoNu = -1, chi2Top = -1;
    float mWHad = -1, mTop_lep = -1, mTop_had = -1, m_ttbar = -1, pt_ttbar = -1, y_ttbar = -99, deltaY_top = -1;
    float pt_lep = -1.0, ptTop_had = -1.0, ptTop_lep = -1.0;
    double weight = 0;

    tree->Branch("xi", &xi, "xi/F");
    tree->Branch("side", &side, "side/I");
    tree->Branch("nJets", &nJets, "nJets/I");
    tree->Branch("nBJets", &nBJets, "nBJets/I");
    tree->Branch("mWHad", &mWHad, "mWHad/F");
    tree->Branch("mTop_lep", &mTop_lep, "mTop_lep/F");
    tree->Branch("mTop_had", &mTop_had, "mTop_had/F");
    tree->Branch("weight", &weight, "weight/D");

    tree->Branch("ch", &ch, "ch/I");
    tree->Branch("ptp", &ptp, "ptp/F");
    tree->Branch("absT", &absT, "absT/F");
    tree->Branch("betaGen", &betaGen, "betaGen/F");
    tree->Branch("lcp", &lcp, "lcp/F");
    tree->Branch("lcm", &lcm, "lcm/F");
    tree->Branch("lcpNoNu", &lcpNoNu, "lcpNoNu/F");
    tree->Branch("lcmNoNu", &lcmNoNu, "lcmNoNu/F");
    tree->Branch("chi2Top", &chi2Top, "chi2Top/F");

    tree->Branch("m_ttbar", &m_ttbar, "m_ttbar/F");
    tree->Branch("pt_ttbar", &pt_ttbar, "pt_ttbar/F");
    tree->Branch("y_ttbar", &y_ttbar, "y_ttbar/F");
    tree->Branch("deltaY_top", &deltaY_top, "deltaY_top/F");

    tree->Branch("pt_lep", &pt_lep, "pt_lep/F");
    tree->Branch("ptTop_had", &ptTop_had, "ptTop_had/F");
    tree->Branch("ptTop_lep", &ptTop_lep, "ptTop_lep/F");

    double event_weight = (nEntries > 0) ? (crossSectionFb/nEntries) : 0.0;

    for (Long64_t iEvent = 0; iEvent < nEntries; iEvent++) {
        treeReader->ReadEntry(iEvent);
        h_event->Fill(0.5);
        if (NLeptonicW(branchParticle) != 1) continue;

        double xiP = -1.0;
        int p_side = 0;
        float proton_ptp = -1.0, proton_absT = -1.0, proton_betaGen = -1.0;

        m_ttbar = -1.0;
        pt_ttbar = -1.0;
        y_ttbar = -99.0;
        deltaY_top = -1.0;
        pt_lep = -1.0;
        ptTop_had = -1.0;
        ptTop_lep = -1.0;

        double ttbarE = 0.0, ttbarPx = 0.0, ttbarPy = 0.0, ttbarPz = 0.0;  
        
        if (branchParticle) {
            for (int k = 0; k < branchParticle->GetEntriesFast(); ++k) {
                GenParticle *p = (GenParticle*) branchParticle->At(k);
		if (IsLastTop(branchParticle, k)) {ttbarE  += p->E; ttbarPz += p->Pz;}
                if (bkg || p->PID != 2212 || p->Status != 1) continue; // || p->M1 < 0) continue;
                //if (((GenParticle *)branchParticle->At(p->M1))->Status != 4) continue;
                p_side = p->Pz > 0 ? +1 : -1;
                xiP = 1.0 - std::fabs(p->Pz) / kEbeam;
                proton_ptp = p->PT;
                proton_absT = (proton_ptp*proton_ptp + xiP*xiP * kMp*kMp)/(1.0 - xiP);
            }
        }


        if (!bkg && p_side == 0) continue;
        if (!bkg) {
            proton_betaGen = (ttbarE + p_side*ttbarPz)/(2.0*kEbeam*xiP);
        }

        bool hasProton = (p_side != 0);

        // Leptons
        std::vector<TLorentzVector> selectedLeptons;
        int channel_type = -1;

        if (branchElectron) {
            for (int i = 0; i < branchElectron->GetEntriesFast(); ++i) {
                Electron *el = (Electron*) branchElectron->At(i);
                if (el->PT > 25.0 && std::abs(el->Eta) < 2.5) {
                    TLorentzVector v; v.SetPtEtaPhiM(el->PT, el->Eta, el->Phi, 0.000511);
                    selectedLeptons.push_back(v);
                    channel_type = 1;
                }
            }
        }
        if (branchMuon) {
            for (int i = 0; i < branchMuon->GetEntriesFast(); ++i) {
                Muon *mu = (Muon*) branchMuon->At(i);
                if (mu->PT > 25.0 && std::abs(mu->Eta) < 2.5) {
                    TLorentzVector v; v.SetPtEtaPhiM(mu->PT, mu->Eta, mu->Phi, 0.1057);
                    selectedLeptons.push_back(v);
                    channel_type = 0;
                }
            }
        }

        // Jets & b-tags
        std::vector<TLorentzVector> jets;
        std::vector<bool> isB;
        int nJet30 = 0, nBTag = 0;

        if (branchJet) {
            for (int i = 0; i < branchJet->GetEntriesFast(); ++i) {
                Jet *jet = (Jet*) branchJet->At(i);
                if (jet->PT > 20.0 && std::abs(jet->Eta) < 2.5) {
                    TLorentzVector jv; jv.SetPtEtaPhiM(jet->PT, jet->Eta, jet->Phi, jet->Mass);
                    jets.push_back(jv);
                    bool is_b = (jet->BTag != 0 && jet->PT > 25.0);
                    isB.push_back(is_b);
                    if (jet->PT > 30.0) ++nJet30;
                    if (is_b) ++nBTag;
                }
            }
        }

        // --- DEFAULT TREE VARIABLE VALUES ---
        xi = hasProton ? xiP : -1.0;
        nJets = jets.size();
        nBJets = nBTag;
        weight = event_weight;

        ch = channel_type;
        side = p_side;
        nj30 = nJet30;
        ptp = proton_ptp;
        absT = proton_absT;
        betaGen = proton_betaGen;

        mWHad = -1.0;
        mTop_lep = -1.0;
        mTop_had = -1.0;
        lcp = -1.0; lcm = -1.0; lcpNoNu = -1.0; lcmNoNu = -1.0;
        chi2Top = -1.0;

        // CUTS
        bool valid_event = (selectedLeptons.size() == 1 && nJet30 >= 2 && nBTag >= 1);

        if (valid_event && branchMissingET && branchMissingET->GetEntriesFast() > 0) {
            MissingET *metObj = (MissingET*) branchMissingET->At(0);
            double met_x = metObj->MET * cos(metObj->Phi);
            double met_y = metObj->MET * sin(metObj->Phi);

            TLorentzVector sys = selectedLeptons[0];
            for (auto &j : jets) sys += j;
            lcpNoNu = sys.E() + sys.Pz();
            lcmNoNu = sys.E() - sys.Pz();

            std::vector<TLorentzVector> nus = NeutrinoSolutions(selectedLeptons[0], met_x, met_y);
            TopFit fit = FitTops(selectedLeptons[0], nus, jets, isB);

            chi2Top = fit.chi2;
            mWHad = fit.mWHad;
            mTop_had = fit.mtHad;
            mTop_lep = fit.mtLep;

            TLorentzVector sysWithNu = sys + Neutrino(nus);
            lcp = sysWithNu.E() + sysWithNu.Pz();
            lcm = sysWithNu.E() - sysWithNu.Pz();

            
		ptTop_had = fit.topHad.Pt();
		ptTop_lep = fit.topLep.Pt();
		
                TLorentzVector ttbar = fit.topHad + fit.topLep;
                m_ttbar = ttbar.M();
                pt_ttbar = ttbar.Pt();
                y_ttbar = ttbar.Rapidity();
                deltaY_top = std::fabs(fit.topHad.Rapidity() - fit.topLep.Rapidity());
            
            
            // Safe to access selectedLeptons[0] here because selectedLeptons.size() == 1
            pt_lep = selectedLeptons[0].Pt();            
            
        }
        tree->Fill();
    }

    h_event->Write();
    outFile->Write();
    outFile->Close();
    std::cout << "Analysis complete! Tree saved to " << outputFile << std::endl;
}
