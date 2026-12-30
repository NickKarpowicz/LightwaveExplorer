#pragma once
#include "Fourier.hpp"
#include "DataStructures.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "vpp/vpp.hpp"
#include <concepts>
#include <vpp/device_vulkan.hpp>
#include "Fourier.hpp"
template <std::floating_point F, vpp::Buffer<vpp::VulkanDevice> Buffer>
struct Allocation {
    GridDescription<F> grid;
    int expansion_factor;
    Buffer workspace;
    Buffer field_time;
    Buffer polarization_time;
    Buffer field_freq;
    Buffer field_freq_next;
    Buffer propagation_const;
    Buffer polarization_const;
    Buffer biaxial_delta;
    Buffer rho_const;
    Buffer rad_laplacian;
    Buffer k;
    Buffer chi_linear;
    Buffer chi_linear_inverse;
    Buffer field_factor;
    Buffer exp_gamma;
    Buffer grid_device;
    Buffer grid_device_b;
    Buffer sum;
    Buffer phase;
    Buffer loaded_field;
    Buffer pulse_spec;
    VulkanFourier<F> d2z;
    VulkanFourier<F> d2z_1d;
    VulkanFourier<F> d2z_polarization;
    Allocation(const SimulationParameterSet& parameters,
        vpp::VulkanDevice& device) :
        grid(parameters.grid_description<F>()),
        expansion_factor(
            1 + grid.is_cylindric
            + 2 * grid.is_cylindric
            * grid.has_plasma),
        workspace(device.create_buffer(
            expansion_factor * 4 * grid.n_grid_complex * sizeof(F))),
        field_time(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        polarization_time(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        field_freq(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        field_freq_next(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        propagation_const(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        polarization_const(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        biaxial_delta(device.create_buffer(2 * grid.n_grid_complex * sizeof(F))),
        rho_const(device.create_buffer(1+grid.is_cylindric * 8 * grid.n_grid_complex * sizeof(F))),
        rad_laplacian(device.create_buffer(1+grid.is_cylindric * expansion_factor * 4 * grid.n_grid_complex * sizeof(F))),
        k(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        chi_linear(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        chi_linear_inverse(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        field_factor(device.create_buffer(4 * grid.n_grid_complex * sizeof(F))),
        exp_gamma(device.create_buffer(2 * grid.n_grid_real * sizeof(F))),
        grid_device(device.create_buffer_from_vec(std::span{&grid, 1})),
        grid_device_b(device.create_buffer_from_vec(std::span{&grid, 1})),
        sum(device.create_buffer(256*sizeof(F))),
        phase(device.create_buffer(4*grid.n_freq*sizeof(F))),
        loaded_field(device.create_buffer(4*grid.n_freq*sizeof(F))),
        pulse_spec(device.create_buffer(2*sizeof(Pulse<F>))),
        d2z(device,grid.n_time,grid.n_space_x,grid.n_space_y,2,FourierKind::R2C),
        d2z_1d(device,grid.n_time,1,1,2*grid.n_space_x*grid.n_space_y,FourierKind::R2C),
        d2z_polarization(device,grid.n_time,grid.n_space_x,grid.n_space_y,2 + 2*grid.has_plasma,FourierKind::R2C)
        {
            field_time.zero();
            field_freq.zero();
            polarization_time.zero();

        }
};
