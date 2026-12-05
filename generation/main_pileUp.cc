/*Compile the program with, 
g++ main_pileUp.cc \
    -o main_pileUp \
    -I/home/shah/app/pythia8/include \
    -I/home/shah/app/HepMC2/include \
    -L/home/shah/app/pythia8/lib \
    -L/home/shah/app/HepMC2/lib \
    -Wl,-rpath,/home/shah/app/pythia8/lib \
    -Wl,-rpath,/home/shah/app/HepMC2/lib \
    -lpythia8 \
    -lHepMC \
    -ldl \
    -O2 \
    -std=c++11
and  run it with, ./main_pileUp */
    
#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC2.h"

#include <iostream>
#include <string>

using namespace Pythia8;

int main() {

	Pythia8ToHepMC toHepMC("output/pileUp.hepmc");
	Pythia pythia;

	pythia.readString("Beams:idA = 2212");
	pythia.readString("Beams:idB = 2212");
	pythia.readString("Beams:eCM = 13000.");

	pythia.readString("SoftQCD:inelastic = on");

	pythia.readString("Random:setSeed = on");
	pythia.readString("Random:seed = 12345");
	
	pythia.readString("Tune:pp = 5"); 

	if (!pythia.init()) {
		std::cerr << "Pythia initialization failed!" << std::endl;
		return 1;
	}

	int nEvents = 10000;
	int nGenerated = 0;

	for (int iEvent = 0; iEvent < nEvents; ++iEvent) {

		// Generate Pythia event
		if (!pythia.next()) {
			std::cerr << "Warning: event " << iEvent
				<< " failed." << std::endl;
			continue;
		}


		toHepMC.writeNextEvent(pythia);

		++nGenerated;

		if ((nGenerated % 10000) == 0) {
			std::cout << "Generated " << nGenerated << " / " << nEvents << " events" << std::endl;
		}
	}
	pythia.stat();

	return 0;
}
