#pragma once
#include "Allocation.hpp"
#include "Fourier.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "vpp/vpp.hpp"
#include <concepts>
#include <vpp/buffer_vulkan.hpp>
#include <vpp/indexing.hpp>

template <std::floating_point F>
bool complex_isnan(std::complex<F>& x){
    return std::isnan(x.real()) || std::isnan(x.imag());
}

template <std::floating_point F>
struct PrepareCartesianGrids : public vpp::VppKernel<PrepareCartesianGrids<F>> {
  const GridDescription<F>* grid;
  std::complex<F>* biaxial_delta;
  std::complex<F>* propagation_const;
  std::complex<F>* polarization_const;
  std::complex<F>* chi_linear;
  void operator()(const vpp::Index3D& index) const {
    const int64_t j = index.y;       // spatial coordinate
    const int64_t k = index.x+1; // temporal
                                                           // coordinate
    const int64_t i = k + j * grid[0].n_freq;

    // frequency being resolved by current thread
    const F f = k * grid->frequency_step;

    // transverse wavevector being resolved
    const F dk =
        j * grid->dk_x -
        (j >= (grid[0].n_space_x / 2)) *
            (grid[0].dk_x * grid[0].n_space_x); // frequency grid in transverse direction
    std::complex<F> ne, no;
    F d = find_crystal_index(grid, index, &ne, &no);
    if (grid[0].crystal_axes == 2 && i < grid[0].n_grid_complex)
      biaxial_delta[i] = d;
    // if the refractive index was returned weird,
    // then the index isn't valid, so set the propagator to zero for that
    // frequency
    if (std::min(ne.real(), no.real()) < 0.9f || complex_isnan(ne) ||
        complex_isnan(no)) {
      propagation_const[i] = {};
      propagation_const[i + grid[0].n_grid_complex] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
      return;
    }

    const std::complex<F> k0 = std::complex<F>(
        twoPi<F>() * grid[0].n0.real() * f / lightC<F>(), 0.0f);
    const std::complex<F> ke = twoPi<F>() * ne * f / lightC<F>();
    const std::complex<F> ko = twoPi<F>() * no * f / lightC<F>();

    // chi11 factor, also multiplied by -sqrt(-1)!
    const std::complex<F> chi11 = (grid[0].uses_millers_rule)
                                    ? std::complex<F>(chi_linear[k].imag(),
                                                    -chi_linear[k].real())
                                    : cOne<std::complex<F>>();
    const std::complex<F> chi12 = (grid[0].uses_millers_rule)
                                    ? std::complex<F>(chi_linear[k + grid[0].n_grid_complex].imag(),
                                                    -chi_linear[k + grid[0].n_grid_complex].real())
                                    : cOne<std::complex<F>>();

    const std::complex<F> kz1 =
        std::sqrt(ke - dk) * std::sqrt(ke + dk);
    const std::complex<F> kz2 =
        std::sqrt(ko - dk) * std::sqrt(ko + dk);

    if (kz1.real() > 0.0f && kz2.real() > 0.0f && !complex_isnan(k0) &&
        !complex_isnan(kz1) && !complex_isnan(kz2)) {
      propagation_const[i] =
          fourierPropagator(ke, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      propagation_const[i + grid[0].n_grid_complex] =
          fourierPropagator(ko, dk, F{}, k0.real(), 0.5f * grid[0].dz);
      polarization_const[i] =
          std::pow(chi_linear[k] + 1.0f, (F)0.25f) * chi11 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz1)) * grid[0].dz;
      polarization_const[i + grid[0].n_grid_complex] =
          std::pow(chi_linear[k + grid[0].n_grid_complex] + 1.0f, F(0.25f)) * chi12 *
          (twoPi<F>() * twoPi<F>() * f * f) /
          ((2.0f * lightC<F>() * lightC<F>() * kz2)) * grid[0].dz;
    } else {
      propagation_const[i] = {};
      propagation_const[i + grid[0].n_grid_complex] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
    }

    if (isComplexNaN(propagation_const[i]) ||
        isComplexNaN(propagation_const[i + grid[0].n_grid_complex]) ||
        isComplexNaN(polarization_const[i]) ||
        isComplexNaN(polarization_const[i + grid[0].n_grid_complex])) {
      propagation_const[i] = {};
      propagation_const[i + grid[0].n_grid_complex] = {};
      polarization_const[i] = {};
      polarization_const[i + grid[0].n_grid_complex] = {};
    }
  }
};


template <std::floating_point F, vpp::Device Device>
void prepare_grids(Device& device, Allocation<F, vpp::VulkanBuffer>& allocation){
    if(allocation.grid.is_3d){

    }
    else if(allocation.grid.is_cylindric){

    }
    else{

    }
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
	// 		static_cast<F>(1.0 / d.s->Ngrid) });
	// d.deviceMemcpy(
	// 	(*sCPU).ExtOut,
	// 	d.s->gridETime1,
	// 	2 * (*sCPU).Ngrid * sizeof(double),
	// 	CopyType::ToHost);
	// getTotalSpectrum(d);

	return 0u;
}
