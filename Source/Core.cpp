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

template <std::floating_point T>
void print_matrix(const std::vector<std::complex<T>>& data, const size_t x_length, const size_t y_length, const size_t pages, const float factor){
    for(size_t p = 0; p<pages;p++){
        size_t offset = p * y_length * x_length;
        for(size_t y = 0; y<y_length; y++){
            for(size_t x = 0; x<x_length; x++){
                float value = factor * std::abs(data[x + y*x_length + offset]);
                if(value>1) std::cout << std::format("\x1b[91m{:2.0f}\x1b[0m", value);
                else std::cout << std::format("\x1b[90m{:2.0f}\x1b[0m", value);
                //std::cout << std::format("{:2.1f} ", factor * data[x + y*x_length].real());
            }
            std::cout << "\n";
        }
        std::cout << "==========\n";
    }
}

template <typename F>
struct TestKernel : public vpp::VppKernel<TestKernel<F>>{
    F* b;
    void operator()(const uint32_t i) const {
        b[i] *= 2.0f;
    }
};
template struct TestKernel<float>;

std::vector<std::complex<float>> forward_pocketfft(std::vector<float>& data_local, uint32_t x_dim, uint32_t y_dim){
    CpuFourier<float> fft(x_dim,y_dim,1,1,FourierKind::R2C);
    std::vector<std::complex<float>> result(y_dim * (x_dim/2u + 1u));
    fft.forward(data_local.data(), result.data());
	return result;
}

std::vector<std::complex<float>> test_vkfft(std::vector<float>& data_local, uint32_t x_dim, uint32_t y_dim){
    vpp::VulkanDevice device;
    VulkanFourier<float> fft(device,x_dim,y_dim,1,1,FourierKind::R2C);
    auto data_vk = device.create_buffer_from_vec(data_local);
    auto result_vk = device.create_buffer(fft.result_buffer_size);
    fft.forward(&(data_vk.buffer), &(result_vk.buffer));
    device.launch_kernel<24>(TestKernel<float>{.b=data_vk.as<float>()},10);
    device.go();
    device.wait();
    return result_vk.to_vec<std::complex<float>>();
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
	//theSim.saveDataSet();
	return 0;
}
