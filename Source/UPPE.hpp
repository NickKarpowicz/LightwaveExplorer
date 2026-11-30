#pragma once
#include "Allocation.hpp"
#include "Fourier.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "vpp/vpp.hpp"
#include <concepts>
#include <vpp/buffer_vulkan.hpp>

template <std::floating_point F, vpp::Device Device>
void prepare_grids(Device& device, Allocation<F, vpp::VulkanBuffer>& allocation){

}

template <std::floating_point F, vpp::Device Device>
void prepare_fields(Device& device, Allocation<F, vpp::VulkanBuffer>& allocation){

}

template <std::floating_point F, vpp::Device Device>
uint32_t solve_uppe(Device& device, SimulationParameterSet& params, Allocation<F, vpp::VulkanBuffer>& allocation){
    std::println("Got grid description: n_grid_real is {}", allocation.grid.n_grid_real);
    if (params.isFDTD) {
		//return solveFDTD(d, sCPU, 5, 0, 1e-6, 1e-6);
	}
	//prepare the propagation arrays
	prepare_grids(device, allocation);
	prepare_fields(device, allocation);

	//canary pointer was here - better way?

	//Core propagation loop
	for (int64_t i = 0; i < allocation.grid.n_steps; ++i) {

		//RK4
		//runRK4Step(d, 0);
		//runRK4Step(d, 1);
		//runRK4Step(d, 2);
		//runRK4Step(d, 3);

		//periodically check if the simulation diverged or was cancelled
		if (params.cancellationCalled) break;
		//if (i % 10 == 0 && d.isTheCanaryPixelNaN(canaryPointer)) break;
		if (!params.isInFittingMode) params.progressCounter->fetch_add(1u);
	}
	if (params.isInFittingMode && !params.isInSequence) params.progressCounter->fetch_add(1u);

	if(params.axesNumber==2){
		// d.deviceLaunch(
		// 	d.s->Nblock / 2,
		// 	d.s->Nthread,
		// 	biaxialRotationKernel {d.dParamsDevice,d.s->gridEFrequency1,false}
		// );
	}
	//take final spectra and transfer the results to the CPU
	// d.deviceMemcpy(
	// 	(*sCPU).EkwOut,
	// 	d.s->gridEFrequency1,
	// 	2 * d.s->NgridC * sizeof(std::complex<double>),
	// 	CopyType::ToHost);
	// d.fft(d.s->gridEFrequency1, d.s->gridETime1, DeviceFFT::Z2D);
	// d.deviceLaunch(
	// 	(int)(d.s->Ngrid / minGridDimension),
	// 	2 * minGridDimension,
	// 	multiplyByConstantKernelD{
	// 		d.s->gridETime1,
	// 		static_cast<deviceFP>(1.0 / d.s->Ngrid) });
	// d.deviceMemcpy(
	// 	(*sCPU).ExtOut,
	// 	d.s->gridETime1,
	// 	2 * (*sCPU).Ngrid * sizeof(double),
	// 	CopyType::ToHost);
	// getTotalSpectrum(d);

	return 0u;
}
