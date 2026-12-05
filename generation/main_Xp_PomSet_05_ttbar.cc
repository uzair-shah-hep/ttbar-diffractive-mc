#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"

#include <cstdlib>
#include <iostream>
#include <string>

using namespace Pythia8;

int main(int argc, char* argv[]) {
    std::string cardFile = (argc > 1) ? argv[1] : "./main_Xp_PomSet_05_ttbar.cmnd";
    std::string outHepMC = (argc > 2) ? argv[2] : "./output/Xp_PomSet_05_ttbar.hepmc";
    int nEvents = (argc > 3) ? std::atoi(argv[3]) : 100;

    Pythia pythia;
    pythia.readFile(cardFile);
    
    pythia.readString("Random:setSeed = on");
    pythia.readString("Random:seed = 12345");

    if (!pythia.init()) {
        std::cerr << "ERROR: Pythia initialization failed using card: " << cardFile << "\n";
        return 1;
    }

    Pythia8ToHepMC toHepMC(outHepMC);

    int nAccepted = 0;
    for (int iEvent = 0; iEvent < nEvents; ++iEvent) {
        if (!pythia.next()) continue;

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
