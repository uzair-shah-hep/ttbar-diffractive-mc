# Standalone $t\bar{t}$ Monte Carlo Analysis Workflow: Pythia 8, MadGraph5, & Delphes

A Monte Carlo simulation and offline analysis pipeline for photon-induced ($p + p \to p + \gamma p \to p + t\bar{t} + X$) and Pomeron-induced ($\mathbb{P} + p \to t\bar{t} + X$) top-quark pair production at $\sqrt{s} = 13\text{ TeV}$.

This repository provides configurable event generation, Delphes detector reconstruction (ATLAS-like), object selection, top-quark kinematic reconstruction, and shape comparison macros.


## 1. Repository Structure

```text
ttbar-diffractive-mc/
├── README.md                           # Main documentation & execution guide
├── config/
│   └── madgraph/
│       ├── allHadronic_ttbar.txt       # MG5_aMC@NLO steering card for all-hadronic ttbar
	├── diLeptonic_ttbar.txt       	# MG5_aMC@NLO steering card for di-leptonic ttbar
	├── semiElastic_ttbar.txt       # MG5_aMC@NLO steering card for semi-elastic ttbar
	└── semiLeptonic_ttbar.txt      # MG5_aMC@NLO steering card for semi-leptonic ttbar
├── generation/
│   ├── Makefile                        # Build script for Pythia 8 / HepMC3 executables
│   ├── main_ap_ttbar_atlas.cc          # Standalone Pythia 8 photon-induced generator
│   ├── main_Xp_PomSet_05_ttbar.cc      # Standalone Pythia 8 Pomeron-induced generator
│   ├── main_Xp_PomSet_05_ttbar.cc      # Minimum-bias / pileup event generator
│   └── main_Xp_PomSet_05_ttbar.cc      # Pythia 8 shower/hadronization interface for LHE
├── analysis/
│   ├── analyze_ttbar_1.cpp             # ROOT/Delphes event selection & TTree writer
    ├── plot_1d.C               	# 1D normalized kinematic comparison macro
    ├── plot_ttbar.C      		# 2D correlation & kinematic phase-space overlay

