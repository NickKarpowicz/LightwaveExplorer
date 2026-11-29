#pragma once
#include "Fourier.hpp"
#include "LightwaveExplorerInterfaceClasses.hpp"
#include "UPPE.hpp"
#include "vpp/vpp.hpp"
#include <concepts>
#include <shared_mutex>
#include <type_traits>
#include <vpp/buffer_vulkan.hpp>
#include "Allocation.hpp"
template <std::floating_point F, vpp::Device DeviceType>
uint32_t fit(const SimulationBatch& launch_parameters){
    return 0u;
}

template <std::floating_point F, vpp::Device Device>
uint32_t solve(SimulationBatch& batch_parameters){
    Device device(batch_parameters.base().assignedGPU);
    Allocation<F, vpp::VulkanBuffer> allocation(batch_parameters.base(), device);
    for(auto&& [m, s] : std::views::zip(batch_parameters.mutexes, batch_parameters.parameters)){
        std::lock_guard<std::shared_mutex> lock(m);
        std::println("Got a mutex!");
        std::println("theta: {}", s.crystalTheta);
        solve_uppe<float, Device>(device,s, allocation);
    }
    return 0u;
}

template <std::floating_point F, vpp::Device DeviceType>
uint32_t solve_sequence(const SimulationParameterSet& launch_parameters){
    return 0u;
}
