#include "Fourier.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "vpp/vpp.hpp"
#include "Core.hpp"
#include <iostream>
#include <vector>
#include <complex>
#include <concepts>
#include <vpp/device_vulkan.hpp>

template <std::floating_point F>
uint32_t run_fitting(const SimulationParameterSet& launch_parameters){
    return 0u;
}


int main(){
    // allocate databases, main structs
    uint32_t device_count = 1;
	SimulationBatch theSim;
	CrystalDatabase db;
	std::atomic_uint32_t progressCounter = 0;
	theSim.base().crystalDatabase = db.db.data();
	theSim.base().progressCounter = &progressCounter;
	// read crystal database
	if (db.db.size() == 0) {
		std::cout << "Could not read crystal database." << std::endl;
		return 12;
	}
	// std::cout << "Read " << db.db.size() << " crystal database entries:" << std::endl;
	// for (int j = 0; j < db.db.size(); ++j) {
	// 	std::cout << "Material " << j << " name: " << db.db[j].crystalName << std::endl;
	// }

	// read from settings file
	if (theSim.sCPU()->readInputParametersFile(db.db.data(), "DefaultValues.ini") == 1) {
		std::cout << "Could not read input file." << std::endl;
		return 13;
	}

	// read optics files if there are any
	int opticCount = 0;
	while(true){
		LoadedInputData newOptic(theSim.base().outputBasePath + "_optic" + std::to_string(opticCount) + ".txt");
		if(newOptic.hasData) theSim.optics.push_back(newOptic);
		else break;
		opticCount++;
	}

	if ((theSim.sCPU()->sequenceString[0] != 'N') && theSim.sCPU()->sequenceString[0] != 0) theSim.sCPU()->isInSequence = true;
	theSim.configure();

	auto simulationTimerBegin = std::chrono::high_resolution_clock::now();

	if (theSim.sCPU()->Nfitting != 0) {
		std::cout << "Running optimization for" << theSim.sCPU()->fittingMaxIterations << "iterations..." << std::endl;

		fit<float,vpp::VulkanDevice>(theSim);

		auto simulationTimerEnd = std::chrono::high_resolution_clock::now();
		std::cout << "Finished after" <<
			1e-6 * (double)(std::chrono::duration_cast<std::chrono::microseconds>(simulationTimerEnd - simulationTimerBegin).count())
			<< "s" << std::endl;
	//	theSim.saveDataSet();

		std::cout << "Optimization result:" << std::endl << "(index, value)" << std::endl;
		for (int i = 0; i < theSim.sCPU()->Nfitting; ++i) {
			std::cout << i << theSim.sCPU()->fittingResult[i] << std::endl;
		}
		return 0;
	}
	// run simulations
	solve<float, vpp::VulkanDevice>(theSim);
	auto simulationTimerEnd = std::chrono::high_resolution_clock::now();
	std::cout << "Finished after " <<
		1e-6 * (double)(std::chrono::duration_cast<std::chrono::microseconds>(simulationTimerEnd - simulationTimerBegin).count())
		<< "s" << std::endl;
	theSim.saveDataSet();
	return 0;
}
