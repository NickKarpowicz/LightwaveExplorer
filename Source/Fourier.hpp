#pragma once
#include "vkFFT.h" // IWYU pragma: keep
#include "pocketfft_hdronly.h"
#include "vkFFT/vkFFT_Structs/vkFFT_Structs.h"
#include <cstddef>
#include <vpp/vpp.hpp>
#include <concepts>
enum class FourierKind{R2C,C2C};



template <std::floating_point F>
struct CpuFourier{
    const ptrdiff_t fp_size;
    const ptrdiff_t complex_size;
    FourierKind fft_kind;
   	pocketfft::shape_t shape;
	pocketfft::shape_t axes;
	pocketfft::stride_t stride_time;
	pocketfft::stride_t stride_freq;
	CpuFourier(
        size_t size_x = 0,
        size_t size_y = 1,
        size_t size_z = 1,
        size_t batch = 1,
        FourierKind kind = FourierKind::C2C
	) : fp_size(static_cast<ptrdiff_t>(sizeof(F))),
	complex_size(2*fp_size),
	fft_kind(kind){
        uint64_t dim = 1;
        ptrdiff_t size_kx = kind == FourierKind::R2C ? size_x / 2u + 1u : size_x;
        if(size_y>1) dim = 2;
        if(size_z>1) dim = 3; //I'm assuming size_y != 1
        ptrdiff_t x_element_size = kind == FourierKind::R2C ? fp_size : complex_size;
        switch (dim){
            case 1:{
                shape = pocketfft::shape_t{size_x};
                axes=pocketfft::shape_t{0};
                stride_time = pocketfft::stride_t{x_element_size};
                stride_freq = pocketfft::stride_t{complex_size};
                }
                break;
            case 2:{
                shape = pocketfft::shape_t{size_y, size_x};
                axes=pocketfft::shape_t{0, 1};
                stride_time = pocketfft::stride_t{
                    x_element_size * static_cast<ptrdiff_t>(size_x),
                    x_element_size};
                stride_freq = pocketfft::stride_t{
                    complex_size * size_kx,
                    complex_size};
                }
                break;
            case 3:{
                shape = pocketfft::shape_t{size_z, size_y, size_x};
                axes=pocketfft::shape_t{0, 1, 2};
                stride_time = pocketfft::stride_t{
                    x_element_size * static_cast<ptrdiff_t>(size_x) * static_cast<ptrdiff_t>(size_y),
                    x_element_size * static_cast<ptrdiff_t>(size_x),
                    x_element_size};
                stride_freq = pocketfft::stride_t{
                    complex_size * size_kx * static_cast<ptrdiff_t>(size_y),
                    complex_size * size_kx,
                    complex_size};
                }
                break;
        }
	}

	void forward(void* in, void* out){
	    switch(fft_kind){
			case FourierKind::C2C:
                pocketfft::c2c(
                    shape,
                    stride_time,
                    stride_freq,
                    axes,
                    pocketfft::FORWARD,
   					reinterpret_cast<std::complex<F>*>(in),
   					reinterpret_cast<std::complex<F>*>(out),
   					1.0f);
                return;
			case FourierKind::R2C:
                pocketfft::r2c(
                    shape,
                    stride_time,
                    stride_freq,
                    axes,
                    pocketfft::FORWARD,
   					reinterpret_cast<F*>(in),
   					reinterpret_cast<std::complex<F>*>(out),
   					1.0f);
                return;
		}
	}

	void backward(void* in, void* out){
	    switch(fft_kind){
			case FourierKind::C2C:
                pocketfft::c2c(
                    shape,
                    stride_time,
                    stride_freq,
                    axes,
                    pocketfft::BACKWARD,
   					reinterpret_cast<std::complex<F>*>(in),
   					reinterpret_cast<std::complex<F>*>(out),
   					1.0f);
                return;
			case FourierKind::R2C:
                pocketfft::r2c(
                    shape,
                    stride_time,
                    stride_freq,
                    axes,
                    pocketfft::BACKWARD,
   					reinterpret_cast<F*>(in),
   					reinterpret_cast<std::complex<F>*>(out),
   					1.0f);
                return;
		}
	}
};

template <std::floating_point F>
struct VulkanFourier{
    uint64_t time_buffer_size;
    uint64_t freq_buffer_size;
    vpp::VulkanDevice& device;
    VkFence vk_fence;
    VkFence vk_fence2;
    VkPhysicalDevice vk_physical_device;
    VkDevice vk_device;
    VkQueue vk_queue;
    VkCommandPool vk_command_pool;
    VkFFTConfiguration configuration_fwd;
    VkFFTConfiguration configuration_bwd;
    VkFFTApplication app_bwd;
    VkFFTApplication app_fwd;
    ~VulkanFourier(){
        deleteVkFFT(&app_fwd);
        deleteVkFFT(&app_bwd);
        device.context->device.destroyFence(vk_fence);
        device.context->device.destroyFence(vk_fence2);
    }
    VulkanFourier(
        vpp::VulkanDevice& in_device,
        size_t size_x = 0,
        size_t size_y = 1,
        size_t size_z = 1,
        size_t batch = 1,
        FourierKind kind = FourierKind::C2C) :
            time_buffer_size(size_x*size_y*size_z*batch*(kind==FourierKind::R2C ? 1u : 2u)*sizeof(F)),
            freq_buffer_size(kind==FourierKind::R2C ?
               (size_x/2u + 1u)*size_y*size_z*batch*2*sizeof(F)
               : size_x*size_y*size_z*batch*2*sizeof(F)),
            device(in_device),
            vk_fence(static_cast<VkFence>(device.context->device.createFence({}))),
            vk_fence2(static_cast<VkFence>(device.context->device.createFence({}))),
            vk_physical_device(static_cast<VkPhysicalDevice>(device.context->physical_device)),
            vk_device(static_cast<VkDevice>(device.context->device)),
            vk_queue(static_cast<VkQueue>(device.context->queue)),
            vk_command_pool(static_cast<VkCommandPool>(device.context->command_pool)),
            configuration_fwd({}),
            app_fwd({}),
            app_bwd({}) {
                uint64_t dim =  size_y > 1u ? (size_z > 1u ? 3u : 2u) : 1u;
                configuration_fwd.physicalDevice = &vk_physical_device;
                configuration_fwd.device = &vk_device;
                configuration_fwd.queue = &vk_queue;
                configuration_fwd.commandPool = &vk_command_pool;
                configuration_fwd.fence = &vk_fence;
                configuration_fwd.FFTdim = dim;
                configuration_fwd.size[0] = size_x;
                configuration_fwd.size[1] = dim > 1 ? size_y : 0;
                configuration_fwd.size[2] = dim > 2 ? size_z : 0;
                configuration_fwd.numberBatches = batch;
                configuration_fwd.bufferSize = &time_buffer_size;
                configuration_fwd.performR2C = 1;//kind == FourierKind::R2C ? 1 : 0;
                configuration_fwd.doublePrecision = sizeof(F) == 8 ? 1 : 0;
                configuration_fwd.isInputFormatted=0;
                configuration_bwd = configuration_fwd;
                configuration_bwd.isOutputFormatted=1;
                configuration_bwd.outputBufferSize = &freq_buffer_size;
                configuration_bwd.makeInversePlanOnly=1;
                configuration_fwd.inputBufferSize = &freq_buffer_size;
                configuration_fwd.makeForwardPlanOnly=1;
                configuration_fwd.isInputFormatted=1;
                configuration_fwd.fence=&vk_fence2;
                VkFFTResult result = initializeVkFFT(&app_bwd, configuration_bwd);
                VkFFTResult result2 = initializeVkFFT(&app_fwd, configuration_fwd);
                if(result!=VKFFT_SUCCESS) std::println("VkFFT Error: {}", static_cast<int64_t>(result));
            }
    void forward(vpp::VulkanBuffer& in, vpp::VulkanBuffer& out){
        VkFFTLaunchParams launch{};
        //launch.outputBuffer = reinterpret_cast<VkBuffer*>(&(out.buffer));
        launch.inputBuffer = reinterpret_cast<VkBuffer*>(&(in.buffer));
        launch.buffer = reinterpret_cast<VkBuffer*>(&(out.buffer));
        launch.commandBuffer = device.get_raw_active_command_buffer();
        VkFFTResult result = VkFFTAppend(&app_fwd,-1,&launch);
        if(result!=VKFFT_SUCCESS) std::println("VkFFT Error: {}", static_cast<int64_t>(result));
    }
    void backward(vpp::VulkanBuffer& in, vpp::VulkanBuffer& out){
        VkFFTLaunchParams launch{};
        launch.outputBuffer = reinterpret_cast<VkBuffer*>(&(out.buffer));
        //launch.inputBuffer = reinterpret_cast<VkBuffer*>(&(in.buffer));
        launch.buffer = reinterpret_cast<VkBuffer*>(&(in.buffer));
        launch.commandBuffer = device.get_raw_active_command_buffer();
        VkFFTResult result = VkFFTAppend(&app_bwd,1,&launch);
        if(result!=VKFFT_SUCCESS) std::println("VkFFT Error: {}", static_cast<int64_t>(result));

    }
};
