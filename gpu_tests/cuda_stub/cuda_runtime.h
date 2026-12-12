// Minimal stand-in for the CUDA runtime headers, ONLY for compile checking
// the .cu sources with clang (-nocudainc) on a machine without the CUDA
// toolkit (gpu_tests/cuda_compile_check.sh). Not used for real builds: the
// declarations follow the CUDA runtime API (error codes and attribute values
// are those of cuda_runtime_api.h / driver_types.h).
#pragma once
#ifndef __CUDACC__
#define __CUDACC__ 1
#endif
#include <cstddef>
#include <cstdint>
#include <cmath>

#define __host__ __attribute__((host))
#define __device__ __attribute__((device))
#define __global__ __attribute__((global))
#define __shared__ __attribute__((shared))
#define __constant__ __attribute__((constant))
#define __forceinline__ __inline__ __attribute__((always_inline))
#define __launch_bounds__(...) __attribute__((launch_bounds(__VA_ARGS__)))

#include <__clang_cuda_builtin_vars.h>

struct dim3 {
  unsigned x, y, z;
  __host__ __device__ dim3(unsigned x_ = 1, unsigned y_ = 1, unsigned z_ = 1) : x(x_), y(y_), z(z_) { }
};

typedef int cudaError_t;
static const cudaError_t cudaSuccess = 0;
static const cudaError_t cudaErrorMemoryAllocation = 2;
static const cudaError_t cudaErrorInsufficientDriver = 35;
static const cudaError_t cudaErrorInvalidDeviceFunction = 98;
static const cudaError_t cudaErrorNoKernelImageForDevice = 209;
static const cudaError_t cudaErrorUnsupportedPtxVersion = 222;
static const cudaError_t cudaErrorLaunchTimeout = 702;
static const cudaError_t cudaErrorNotSupported = 801;
enum cudaDeviceAttr { cudaDevAttrClockRate = 13, cudaDevAttrMultiProcessorCount = 16, cudaDevAttrKernelExecTimeout = 17,
                      cudaDevAttrMemoryPoolsSupported = 115 };
struct cudaFuncAttributes { size_t sharedSizeBytes, constSizeBytes, localSizeBytes; int maxThreadsPerBlock, numRegs,
                            ptxVersion, binaryVersion; };
typedef struct CUstream_st* cudaStream_t;
typedef struct CUevent_st* cudaEvent_t;
typedef struct CUmemPool_st* cudaMemPool_t;
enum cudaMemcpyKind { cudaMemcpyHostToDevice = 1, cudaMemcpyDeviceToHost = 2 };
enum cudaMemPoolAttr { cudaMemPoolAttrReleaseThreshold = 4 };
static const unsigned cudaStreamNonBlocking = 1;
struct cudaDeviceProp { char name[256]; size_t totalGlobalMem; int major, minor; };

extern "C" {
const char* cudaGetErrorString(cudaError_t);
const char* cudaGetErrorName(cudaError_t);
cudaError_t cudaDeviceGetAttribute(int*, cudaDeviceAttr, int);
cudaError_t cudaRuntimeGetVersion(int*);
cudaError_t cudaDriverGetVersion(int*);
cudaError_t cudaFuncGetAttributes(cudaFuncAttributes*, const void*);
cudaError_t cudaGetLastError();
cudaError_t cudaGetDeviceCount(int*);
cudaError_t cudaGetDevice(int*);
cudaError_t cudaSetDevice(int);
cudaError_t cudaGetDeviceProperties(cudaDeviceProp*, int);
cudaError_t cudaDeviceGetDefaultMemPool(cudaMemPool_t*, int);
cudaError_t cudaMemPoolSetAttribute(cudaMemPool_t, cudaMemPoolAttr, void*);
cudaError_t cudaStreamCreateWithFlags(cudaStream_t*, unsigned);
cudaError_t cudaStreamDestroy(cudaStream_t);
cudaError_t cudaStreamSynchronize(cudaStream_t);
cudaError_t cudaDeviceSynchronize();
cudaError_t cudaMalloc(void**, size_t);
cudaError_t cudaFree(void*);
cudaError_t cudaMallocHost(void**, size_t);
cudaError_t cudaFreeHost(void*);
cudaError_t cudaMallocAsync(void**, size_t, cudaStream_t);
cudaError_t cudaFreeAsync(void*, cudaStream_t);
cudaError_t cudaMemcpy(void*, const void*, size_t, cudaMemcpyKind);
cudaError_t cudaMemcpyAsync(void*, const void*, size_t, cudaMemcpyKind, cudaStream_t);
cudaError_t cudaMemset(void*, int, size_t);
cudaError_t cudaMemsetAsync(void*, int, size_t, cudaStream_t);
cudaError_t cudaMemGetInfo(size_t*, size_t*);
cudaError_t cudaEventCreate(cudaEvent_t*);
cudaError_t cudaEventRecord(cudaEvent_t, cudaStream_t = 0);
cudaError_t cudaEventElapsedTime(float*, cudaEvent_t, cudaEvent_t);
cudaError_t cudaEventDestroy(cudaEvent_t);
cudaError_t cudaDeviceGetPCIBusId(char*, int, int);
unsigned __cudaPushCallConfiguration(dim3 gridDim, dim3 blockDim, size_t sharedMem = 0, cudaStream_t stream = 0);
cudaError_t cudaConfigureCall(dim3 gridDim, dim3 blockDim, size_t sharedMem = 0, cudaStream_t stream = 0);
}

template<class T> cudaError_t cudaFuncGetAttributes(cudaFuncAttributes* a, T* entry) {
  return cudaFuncGetAttributes(a, (const void*)entry);
}

// Device intrinsics used by the code
__device__ inline long long __shfl_xor_sync(unsigned mask, long long v, int lane) {
  int lo = (int)(v & 0xffffffff), hi = (int)(v >> 32);
  lo = __nvvm_shfl_sync_bfly_i32(mask, lo, lane, 0x1f);
  hi = __nvvm_shfl_sync_bfly_i32(mask, hi, lane, 0x1f);
  return ((long long)(unsigned)lo) | ((long long)hi << 32);
}
__device__ inline long __shfl_xor_sync(unsigned mask, long v, int lane) {
  return (long)__shfl_xor_sync(mask, (long long)v, lane);
}
__device__ inline long long clock64() { return (long long)__nvvm_read_ptx_sreg_clock64(); }
__device__ inline double ceil(double x) { return __builtin_ceil(x); }
__device__ inline double floor(double x) { return __builtin_floor(x); }
