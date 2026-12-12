/* Stand-in for the CUDA runtime library, ONLY for build-system tests (gpu_tests/cuda_build_check.sh): links like
   libcudart, reports CUDA 12.9 without a driver nor a device. */
#include <stddef.h>
typedef int cudaError_t;
const char* cudaGetErrorString(cudaError_t e) { return e == 100 ? "no CUDA-capable device is detected" : "stub runtime"; }
const char* cudaGetErrorName(cudaError_t e) { return e == 100 ? "cudaErrorNoDevice" : "cudaErrorStub"; }
cudaError_t cudaGetLastError(void) { return 0; }
cudaError_t cudaGetDeviceCount(int* n) { *n = 0; return 100; }
cudaError_t cudaRuntimeGetVersion(int* v) { *v = 12090; return 0; }
cudaError_t cudaDriverGetVersion(int* v) { *v = 0; return 0; }
#define STUB(name) cudaError_t name() { return 100; }
STUB(cudaGetDevice) STUB(cudaSetDevice) STUB(cudaGetDeviceProperties) STUB(cudaDeviceGetDefaultMemPool)
STUB(cudaMemPoolSetAttribute) STUB(cudaStreamCreateWithFlags) STUB(cudaStreamDestroy) STUB(cudaStreamSynchronize)
STUB(cudaDeviceSynchronize) STUB(cudaMalloc) STUB(cudaFree) STUB(cudaMallocHost) STUB(cudaFreeHost) STUB(cudaMallocAsync)
STUB(cudaFreeAsync) STUB(cudaMemcpy) STUB(cudaMemcpyAsync) STUB(cudaMemset) STUB(cudaMemsetAsync) STUB(cudaMemGetInfo)
STUB(cudaDeviceGetAttribute) STUB(cudaFuncGetAttributes) STUB(cudaEventCreate) STUB(cudaEventRecord)
STUB(cudaEventElapsedTime) STUB(cudaEventDestroy) STUB(cudaDeviceGetPCIBusId)
STUB(cudaConfigureCall) STUB(cudaSetupArgument) STUB(cudaLaunch) STUB(cudaLaunchKernel) STUB(__cudaPushCallConfiguration)
STUB(__cudaPopCallConfiguration) STUB(__cudaRegisterFunction) STUB(__cudaRegisterVar) STUB(__cudaUnregisterFatBinary)
void** __cudaRegisterFatBinary(void* p) { static void* h; return &h; }
void __cudaRegisterFatBinaryEnd(void** h) { }
