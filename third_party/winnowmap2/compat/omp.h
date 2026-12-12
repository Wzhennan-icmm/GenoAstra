/* GenoAstra: stand-in omp.h for compilers without OpenMP (Apple clang on macOS, clang without libomp).
   Winnowmap2 includes <omp.h> but calls no OpenMP function: its parallel regions run with
   OMP_PER_READ_THREADS=1 thread, and the pragmas are ignored without -fopenmp. This directory is searched
   after the system directories (-idirafter), so the compiler's own omp.h is used when there is one. */
#ifndef GENOASTRA_OMP_STUB_H
#define GENOASTRA_OMP_STUB_H
#endif
