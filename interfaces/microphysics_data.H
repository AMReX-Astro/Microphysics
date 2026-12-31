#ifndef MICROPHYSICS_DATA_H
#define MICROPHYSICS_DATA_H

#include <AMReX_Gpu.H>
#include <type_traits>

namespace microphysics {

#ifdef AMREX_USE_GPU
namespace detail {
    template <typename T>
    inline AMREX_DEVICE_GLOBAL_VARIABLE(T, device){};
}
#endif

/// One host source of truth per distinct data type. Publish changes from
/// the host control thread between kernels, never from a parallel region.
template <typename T>
class Data {
    static_assert(std::is_trivially_copyable_v<T>);
    inline static T host{};

    static void publish ()
    {
#ifdef AMREX_USE_CUDA
        AMREX_CUDA_SAFE_CALL(cudaMemcpyToSymbolAsync(detail::device<T>, &host, sizeof(T), 0,
                                                    cudaMemcpyHostToDevice, cudaStreamLegacy));
        AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(cudaStreamLegacy));
#elif defined(AMREX_USE_HIP)
        AMREX_HIP_SAFE_CALL(hipMemcpyToSymbol(detail::device<T>, &host, sizeof(T), 0, hipMemcpyHostToDevice));
#elif defined(AMREX_USE_SYCL)
        amrex::Gpu::synchronize();
        amrex::Gpu::memcpy_from_host_to_device_global_async(detail::device<T>, &host, sizeof(T));
        amrex::Gpu::streamSynchronize();
#endif
    }

public:
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    static T const& get () noexcept
    {
        AMREX_IF_ON_HOST((return host;))
#ifdef AMREX_USE_SYCL
        AMREX_IF_ON_DEVICE((return detail::device<T>.get();))
#else
        AMREX_IF_ON_DEVICE((return detail::device<T>;))
#endif
    }

    template <typename Member>
    static void set (Member T::* field, Member value)
    {
        if (host.*field != value) {
            host.*field = value;
            publish();
        }
    }

    /// Populate large tables in place and publish only once.
    template <typename F>
    static void initialize (F fill)
    {
        fill(host);
        publish();
    }
};

}
#endif
