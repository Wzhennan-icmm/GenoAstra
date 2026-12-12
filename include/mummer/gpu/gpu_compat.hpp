// Portability layer so that the same algorithm source compiles both as
// CUDA device code (nvcc / clang -x cuda) and as plain host C++ (used
// for the CPU fallback path and for the emulation test build).
//
// Code written against this header follows a "group SPMD" discipline:
//  - uniform scalar state is replicated in every thread of a group and is
//    only ever updated from values that are identical in all threads
//    (results of group reductions / broadcasts);
//  - data parallel work is expressed with group_for(), which ends with a
//    group barrier;
//  - reductions go through the grp_* helpers and return the same value in
//    every thread of the group.
// On the host a group is a single thread, so all helpers degenerate to
// plain sequential code and the barrier is a no-op.
//
// On the device a group is a CUDA thread block. Requirements: blockDim.x
// is a multiple of 32 and <= 1024, every thread of the block calls each
// helper (no divergence around helpers).
//
// Tests only: with MGPU_HOST_SIMT defined, a group is a set of real host
// threads (gpu_tests/dp_simt_test.cc) with a barrier and the semantics of
// the warp shuffles, so that the parallel code paths can be checked on a
// machine without a GPU.

#ifndef __MUMMER_GPU_COMPAT_HPP__
#define __MUMMER_GPU_COMPAT_HPP__

#include <cstdint>
#include <climits>

#if defined(__CUDACC__)
#  define MGPU_HD     __host__ __device__
#  define MGPU_DEV    __device__
#  define MGPU_INLINE __forceinline__
#else
#  define MGPU_HD
#  define MGPU_DEV
#  define MGPU_INLINE inline
#endif

#if defined(__CUDA_ARCH__)
#  define MGPU_DEVICE_PASS 1
#endif
// Code compiled for a group of several threads: CUDA device code, or the host test emulation
#if defined(MGPU_DEVICE_PASS) || defined(MGPU_HOST_SIMT)
#  define MGPU_PARALLEL 1
#endif


namespace mummer {
namespace gpu {

// Two's complement wrapping arithmetic on 64 bit integers. The original
// CPU code relies on (unguarded) signed overflow behaving like wrapping
// arithmetic in a few corner cases. Make it explicit so host and device
// give the same answer.
MGPU_HD MGPU_INLINE int64_t wadd(int64_t a, int64_t b) {
  return (int64_t)((uint64_t)a + (uint64_t)b);
}
MGPU_HD MGPU_INLINE int64_t wsub(int64_t a, int64_t b) {
  return (int64_t)((uint64_t)a - (uint64_t)b);
}

#if defined(MGPU_HOST_SIMT) && !defined(MGPU_DEVICE_PASS)
// Shared state of an emulated thread block. The test provides the barrier and a way to let another thread of the
// block run (host threads, or cooperative fibers run in a random order).
struct simt_block {
  void   (*sync)(simt_block*);            // barrier of the block
  void   (*wsync)(simt_block*, int warp); // barrier of the 32 threads of a warp (the shuffles)
  void   (*pause)(simt_block*);           // let another thread of the block run
  void*    ctx;
  int64_t* xa;                   // shuffle exchange slots, one per thread
  int64_t* xb;
  int      jitter;               // > 0: threads pause at random points, about once in 'jitter' times
};
#endif

// Size of the scratch areas a group needs: smem64 >= MGPU_SMEM64 entries, smem32 >= 64
#define MGPU_SMEM64 128

struct group_t {
  int         rank;   // thread index in group
  int         size;   // number of threads in group
  int64_t*    smem64; // device: shared scratch, at least MGPU_SMEM64 entries
  int*        smem32; // device: shared scratch, at least 64 entries
  mutable int parity; // scratch half used by the next one barrier reduction (grp_*1 helpers)
#if defined(MGPU_HOST_SIMT) && !defined(MGPU_DEVICE_PASS)
  simt_block* simt;
#endif
  MGPU_HD group_t() : rank(0), size(1), smem64(nullptr), smem32(nullptr), parity(0)
#if defined(MGPU_HOST_SIMT) && !defined(MGPU_DEVICE_PASS)
    , simt(nullptr)
#endif
  { }
};

#if defined(MGPU_HOST_SIMT) && !defined(MGPU_DEVICE_PASS)
inline void simt_jitter(const group_t& g) {
  if(g.simt->jitter > 0) {
    static thread_local uint64_t s = 0x9e3779b97f4a7c15ULL;
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    if((s % (uint64_t)g.simt->jitter) == 0) g.simt->pause(g.simt);
  }
}
#endif

MGPU_HD MGPU_INLINE void grp_sync(const group_t& g) {
#if defined(MGPU_DEVICE_PASS)
  __syncthreads();
#elif defined(MGPU_HOST_SIMT)
  simt_jitter(g);
  g.simt->sync(g.simt);
#else
  (void)g;
#endif
}

// a ^ off and b ^ off exchanged with the lane rank ^ off of the same warp (like __shfl_xor_sync on a full warp)
MGPU_HD MGPU_INLINE void grp_shfl_xor2(const group_t& g, int64_t a, int64_t b, int off, int64_t& oa, int64_t& ob) {
#if defined(MGPU_DEVICE_PASS)
  (void)g;
  const unsigned full = 0xffffffffu;
  oa = __shfl_xor_sync(full, (long long)a, off);
  ob = __shfl_xor_sync(full, (long long)b, off);
#elif defined(MGPU_HOST_SIMT)
  // Warp synchronous, like the hardware: the other warps of the block are not waited for
  g.simt->xa[g.rank] = a;
  g.simt->xb[g.rank] = b;
  simt_jitter(g);
  g.simt->wsync(g.simt, g.rank >> 5);
  const int partner = (g.rank & ~31) | ((g.rank & 31) ^ off);
  oa = g.simt->xa[partner];
  ob = g.simt->xb[partner];
  simt_jitter(g);
  g.simt->wsync(g.simt, g.rank >> 5);
#else
  (void)g; (void)off;
  oa = a; ob = b;
#endif
}

template<typename F>
MGPU_HD MGPU_INLINE void group_for(const group_t& g, int64_t lo, int64_t hi, F f) {
#if defined(MGPU_DEVICE_PASS)
  for(int64_t i = lo + g.rank; i < hi; i += g.size) f(i);
  grp_sync(g);
#elif defined(MGPU_HOST_SIMT)
  for(int64_t i = lo + g.rank; i < hi; i += g.size) { f(i); simt_jitter(g); }
  grp_sync(g);
#else
  for(int64_t i = lo; i < hi; ++i) f(i);
#endif
}

// Run f in thread 0 only, then barrier.
template<typename F>
MGPU_HD MGPU_INLINE void group_single(const group_t& g, F f) {
#if defined(MGPU_PARALLEL)
  if(g.rank == 0) f();
  grp_sync(g);
#else
  f();
#endif
}

// Arg-max: returns the max value 'v' over the group and the largest index
// 'idx' among the threads holding that max. Threads not participating
// should pass (INT64_MIN, -1).
MGPU_HD MGPU_INLINE void grp_argmax_last(const group_t& g, int64_t& v, int64_t& idx) {
#if defined(MGPU_PARALLEL)
  for(int off = 16; off > 0; off >>= 1) {
    int64_t ov, oi;
    grp_shfl_xor2(g, v, idx, off, ov, oi);
    if(ov > v || (ov == v && oi > idx)) { v = ov; idx = oi; }
  }
  const int warp = g.rank >> 5, lane = g.rank & 31, nwarps = (g.size + 31) >> 5;
  grp_sync(g);
  if(lane == 0) { g.smem64[warp] = v; g.smem64[32 + warp] = idx; }
  grp_sync(g);
  v = g.smem64[0]; idx = g.smem64[32];
  for(int w = 1; w < nwarps; ++w) {
    const int64_t ov = g.smem64[w], oi = g.smem64[32 + w];
    if(ov > v || (ov == v && oi > idx)) { v = ov; idx = oi; }
  }
  grp_sync(g);
#else
  (void)g; (void)v; (void)idx;
#endif
}

// Min of mn and max of mx over the group.
MGPU_HD MGPU_INLINE void grp_minmax(const group_t& g, int64_t& mn, int64_t& mx) {
#if defined(MGPU_PARALLEL)
  for(int off = 16; off > 0; off >>= 1) {
    int64_t omn, omx;
    grp_shfl_xor2(g, mn, mx, off, omn, omx);
    if(omn < mn) mn = omn;
    if(omx > mx) mx = omx;
  }
  const int warp = g.rank >> 5, lane = g.rank & 31, nwarps = (g.size + 31) >> 5;
  grp_sync(g);
  if(lane == 0) { g.smem64[warp] = mn; g.smem64[32 + warp] = mx; }
  grp_sync(g);
  mn = g.smem64[0]; mx = g.smem64[32];
  for(int w = 1; w < nwarps; ++w) {
    if(g.smem64[w] < mn) mn = g.smem64[w];
    if(g.smem64[32 + w] > mx) mx = g.smem64[32 + w];
  }
  grp_sync(g);
#else
  (void)g; (void)mn; (void)mx;
#endif
}

// Same reductions with fewer barriers (DP kernel v1). A group of one warp uses the shuffle result directly: every
// lane holds the full result, no scratch memory and no barrier. A group of several warps combines the per warp
// results through one half of the scratch area and a single barrier; consecutive calls alternate between the two
// halves, so a half is written again only after the barrier of the next call, which every thread reaches after
// reading it. All the threads of the group must make the same sequence of grp_*1 calls.
MGPU_HD MGPU_INLINE void grp_argmax_last1(const group_t& g, int64_t& v, int64_t& idx) {
#if defined(MGPU_PARALLEL)
  for(int off = 16; off > 0; off >>= 1) {
    int64_t ov, oi;
    grp_shfl_xor2(g, v, idx, off, ov, oi);
    if(ov > v || (ov == v && oi > idx)) { v = ov; idx = oi; }
  }
  if(g.size <= 32) return;
  const int warp = g.rank >> 5, lane = g.rank & 31, nwarps = (g.size + 31) >> 5;
  int64_t* s = g.smem64 + 64 * g.parity;
  g.parity ^= 1;
  if(lane == 0) { s[warp] = v; s[32 + warp] = idx; }
  grp_sync(g);
  v = s[0]; idx = s[32];
  for(int w = 1; w < nwarps; ++w) {
    const int64_t ov = s[w], oi = s[32 + w];
    if(ov > v || (ov == v && oi > idx)) { v = ov; idx = oi; }
  }
#else
  (void)g; (void)v; (void)idx;
#endif
}

MGPU_HD MGPU_INLINE void grp_minmax1(const group_t& g, int64_t& mn, int64_t& mx) {
#if defined(MGPU_PARALLEL)
  for(int off = 16; off > 0; off >>= 1) {
    int64_t omn, omx;
    grp_shfl_xor2(g, mn, mx, off, omn, omx);
    if(omn < mn) mn = omn;
    if(omx > mx) mx = omx;
  }
  if(g.size <= 32) return;
  const int warp = g.rank >> 5, lane = g.rank & 31, nwarps = (g.size + 31) >> 5;
  int64_t* s = g.smem64 + 64 * g.parity;
  g.parity ^= 1;
  if(lane == 0) { s[warp] = mn; s[32 + warp] = mx; }
  grp_sync(g);
  mn = s[0]; mx = s[32];
  for(int w = 1; w < nwarps; ++w) {
    if(s[w] < mn) mn = s[w];
    if(s[32 + w] > mx) mx = s[32 + w];
  }
#else
  (void)g; (void)mn; (void)mx;
#endif
}

// Broadcast a value from thread 0.
MGPU_HD MGPU_INLINE int64_t grp_bcast(const group_t& g, int64_t v) {
#if defined(MGPU_PARALLEL)
  grp_sync(g);
  if(g.rank == 0) g.smem64[0] = v;
  grp_sync(g);
  v = g.smem64[0];
  grp_sync(g);
#else
  (void)g;
#endif
  return v;
}

} // namespace gpu
} // namespace mummer

#endif // __MUMMER_GPU_COMPAT_HPP__
