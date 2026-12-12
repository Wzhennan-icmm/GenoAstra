// zlib or, without zlib, a stdio replacement of the few gz functions used
// to read FASTA files (no gzipped input then).
#ifndef __MUMMER_GZ_COMPAT_HPP__
#define __MUMMER_GZ_COMPAT_HPP__

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#if defined(HAVE_ZLIB_H) && defined(HAVE_LIBZ)
#include <zlib.h>
#else
#include <cstdio>
#define MUMMER_NO_ZLIB 1
typedef FILE* gzFile;
#ifndef Z_OK
#define Z_OK 0
#define Z_STREAM_END 1
#endif
static inline gzFile gzopen(const char* p, const char* m) { return fopen(p, m); }
static inline gzFile gzdopen(int fd, const char* m) { return fdopen(fd, m); }
static inline int gzread(gzFile f, void* b, unsigned n) { return (int)fread(b, 1, n, f); }
static inline char* gzgets(gzFile f, char* b, int n) { return fgets(b, n, f); }
static inline int gzgetc(gzFile f) { return fgetc(f); }
static inline int gzbuffer(gzFile, unsigned) { return 0; }
static inline int gzclose(gzFile f) { return fclose(f); }
static inline const char* gzerror(gzFile f, int* err) { *err = ferror(f) ? -1 : Z_OK; return *err ? "read error" : ""; }
#endif

#endif
