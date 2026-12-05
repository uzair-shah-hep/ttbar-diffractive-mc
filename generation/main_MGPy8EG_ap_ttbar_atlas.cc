#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"

#include <cstdlib>
#include <iostream>
#include <string>

using namespace Pythia8;

int main(int argc, char* argv[]) {
    std::string cardFile = (argc > 1) ? argv[1] : "./main_MGPy8EG_ap_ttbar_atlas.cmnd";
    std::string lheFile  = (argc > 2) ? argv[2] : "/home/shah/app/MG5_aMC_v3_5_16/output/semiElastic/Events/run_01/unweighted_events.lhe";
    std::string outHepMC = (argc > 3) ? argv[3] : "./output/MGPy8EG_ap_ttbar_atlas.hepmc";
    int nEvents = (argc > 4) ? std::atoi(argv[4]) : 100;

    Pythia pythia;
    pythia.readFile(cardFile);
    pythia.readString("Beams:frameType = 4");
    pythia.readString("Beams:LHEF = " + lheFile);
    pythia.readString("Main:numberOfEvents = " + std::to_string(nEvents));

    if (!pythia.init()) {
        std::cerr << "ERROR: Pythia LHE initialization failed using card: " << cardFile << "\n";
        return 1;
    }

    Pythia8ToHepMC toHepMC(outHepMC);

    int nAccepted = 0;
    int maxLoop = pythia.mode("Main:numberOfEvents");
    for (int iEvent = 0; iEvent < maxLoop; ++iEvent) {
        if (!pythia.next()) break;

        bool hasTop = false;
        bool hasAntiTop = false;
        for (int i = 0; i < pythia.event.size(); ++i) {
            if (pythia.event[i].id() == 6) hasTop = true;
            if (pythia.event[i].id() == -6) hasAntiTop = true;
        }
        if (!hasTop || !hasAntiTop) continue;

        toHepMC.writeNextEvent(pythia);
        ++nAccepted;
    }

    pythia.stat();
    std::cout << "Written " << nAccepted << " events to " << outHepMC << "\n";
    return 0;
}
