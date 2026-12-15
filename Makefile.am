##########################
# Automake configuration #
##########################
ACLOCAL_AMFLAGS = -I m4

AM_CPPFLAGS = -Wall -I$(srcdir)/include -DMUMMER_BINDIR=\"$(bindir)\"
AM_CXXFLAGS = -std=c++17 $(EXTRA_CXXFLAGS)
AM_LDFLAGS = -lpthread

# Pre-declare all used variables.
bin_PROGRAMS =
bin_SCRIPTS =
pkglibexec_SCRIPTS =
pkglibexec_PROGRAMS =
noinst_SCRIPTS =
noinst_HEADERS =
EXTRA_DIST = README_MUMmer4.md README.zh-CN.md examples/genoastra-demo.paf examples/genoastra-demo.svg LICENSE.md COPYRIGHT ACKNOWLEDGEMENTS
CLEANFILES =
DISTCLEANFILES =
check_PROGRAMS =
check_SCRIPTS =
TESTS =
TEST_EXTENSIONS =
BUILT_SOURCES =

# Where to install
script_libdir = $(pkglibdir)
pkgconfigdir = $(libdir)/pkgconfig
pkgconfig_DATA = mummer.pc

# Special cleaning rules. Like CLEANFILES and DISTCLEANFILES, but for
# directories.
CLEANDIRS =
DISTCLEANDIRS =
clean-local: clean-local-dirs
distclean-local: distclean-local-dirs
.PHONY: clean-local-dirs distclean-local-dirs
clean-local-dirs:
	-rm -rf $(CLEANDIRS)
distclean-local-dirs:
	-rm -rf $(DISTCLEANDIRS)

# yaggo rules
include yaggo.mk

# For distcheck
AM_DISTCHECK_CONFIGURE_FLAGS=--enable-perl-binding --enable-ruby-binding --enable-python-binding

##############################
# Build library libumdmummer #
##############################
lib_LTLIBRARIES = libumdmummer.la
LDADD = libumdmummer.la
libumdmummer_la_SOURCES  = src/essaMEM/sparseSA.cpp src/essaMEM/sssort_compact.cc
libumdmummer_la_SOURCES += src/tigr/mgaps.cc src/tigr/postnuc.cc	\
                           src/tigr/sw_align.cc src/tigr/tigrinc.cc
libumdmummer_la_SOURCES += src/umd/nucmer.cc
# GPU back end (device independent part + CPU emulation engine). The CUDA
# engine itself is linked into nucmer only (see below).
libumdmummer_la_SOURCES += src/gpu/gpu_backend.cc src/gpu/gpu_engine_host.cc
noinst_HEADERS += src/gpu/gpu_engine.hpp
# Alternative engines: conversion to MUMmer alignments, and the LASTZ engine
# (parallel LASTZ worker processes). Always built.
libumdmummer_la_SOURCES += src/alt/alt_align.cc src/alt/lastz_parallel.cc src/alt/lastz_engine.cc
noinst_HEADERS += src/alt/gz_compat.hpp

# minimap2 / Winnowmap2 engines and chaining modules (vendored sources in
# third_party/). minimap2 is C; Winnowmap2 is compiled as C++ (as upstream)
# with all its global names prefixed by wm2_ (wm2_prefix.h), so that both
# can be linked in the same library.
MM2_CSRC = third_party/minimap2/kthread.c third_party/minimap2/kalloc.c third_party/minimap2/misc.c	\
                third_party/minimap2/bseq.c third_party/minimap2/sketch.c third_party/minimap2/sdust.c		\
                third_party/minimap2/options.c third_party/minimap2/index.c third_party/minimap2/lchain.c	\
                third_party/minimap2/align.c third_party/minimap2/hit.c third_party/minimap2/seed.c		\
                third_party/minimap2/jump.c third_party/minimap2/map.c third_party/minimap2/format.c		\
                third_party/minimap2/pe.c third_party/minimap2/esterr.c third_party/minimap2/splitidx.c		\
                third_party/minimap2/ksw2_ll_sse.c third_party/minimap2/ksw2_extz2_sse.c			\
                third_party/minimap2/ksw2_extd2_sse.c third_party/minimap2/ksw2_exts2_sse.c
MM2_HDRS = third_party/minimap2/minimap.h third_party/minimap2/mmpriv.h third_party/minimap2/bseq.h	\
              third_party/minimap2/kalloc.h third_party/minimap2/kdq.h third_party/minimap2/khash.h		\
              third_party/minimap2/krmq.h third_party/minimap2/kseq.h third_party/minimap2/ksort.h		\
              third_party/minimap2/ksw2.h third_party/minimap2/kthread.h third_party/minimap2/kvec.h		\
              third_party/minimap2/sdust.h
WM2_CCSRC = third_party/winnowmap2/build/wm2_align.cc \
                 third_party/winnowmap2/build/wm2_bseq.cc \
                 third_party/winnowmap2/build/wm2_chain.cc \
                 third_party/winnowmap2/build/wm2_esterr.cc \
                 third_party/winnowmap2/build/wm2_format.cc \
                 third_party/winnowmap2/build/wm2_hit.cc \
                 third_party/winnowmap2/build/wm2_index.cc \
                 third_party/winnowmap2/build/wm2_kalloc.cc \
                 third_party/winnowmap2/build/wm2_ksw2_extd2_sse.cc \
                 third_party/winnowmap2/build/wm2_ksw2_exts2_sse.cc \
                 third_party/winnowmap2/build/wm2_ksw2_extz2_sse.cc \
                 third_party/winnowmap2/build/wm2_ksw2_ll_sse.cc \
                 third_party/winnowmap2/build/wm2_kthread.cc \
                 third_party/winnowmap2/build/wm2_map.cc \
                 third_party/winnowmap2/build/wm2_misc.cc \
                 third_party/winnowmap2/build/wm2_options.cc \
                 third_party/winnowmap2/build/wm2_pe.cc \
                 third_party/winnowmap2/build/wm2_sdust.cc \
                 third_party/winnowmap2/build/wm2_sketch.cc \
                 third_party/winnowmap2/build/wm2_splitidx.cc
WM2_DIST = third_party/winnowmap2/src/align.c \
           third_party/winnowmap2/src/bseq.c \
           third_party/winnowmap2/src/chain.c \
           third_party/winnowmap2/src/esterr.c \
           third_party/winnowmap2/src/format.c \
           third_party/winnowmap2/src/hit.c \
           third_party/winnowmap2/src/index.c \
           third_party/winnowmap2/src/kalloc.c \
           third_party/winnowmap2/src/ksw2_extd2_sse.c \
           third_party/winnowmap2/src/ksw2_exts2_sse.c \
           third_party/winnowmap2/src/ksw2_extz2_sse.c \
           third_party/winnowmap2/src/ksw2_ll_sse.c \
           third_party/winnowmap2/src/kthread.c \
           third_party/winnowmap2/src/map.c \
           third_party/winnowmap2/src/misc.c \
           third_party/winnowmap2/src/options.c \
           third_party/winnowmap2/src/pe.c \
           third_party/winnowmap2/src/sdust.c \
           third_party/winnowmap2/src/sketch.c \
           third_party/winnowmap2/src/splitidx.c \
           third_party/winnowmap2/src/minimap.h third_party/winnowmap2/src/mmpriv.h			\
           third_party/winnowmap2/src/bseq.h third_party/winnowmap2/src/kalloc.h			\
           third_party/winnowmap2/src/kdq.h third_party/winnowmap2/src/khash.h				\
           third_party/winnowmap2/src/kseq.h third_party/winnowmap2/src/ksort.h				\
           third_party/winnowmap2/src/ksw2.h third_party/winnowmap2/src/kthread.h			\
           third_party/winnowmap2/src/kvec.h third_party/winnowmap2/src/sdust.h				\
           third_party/winnowmap2/ext/bloom/bloom_filter.hpp third_party/winnowmap2/wm2_prefix.h third_party/winnowmap2/compat/omp.h	\
           third_party/winnowmap2/LICENSE third_party/winnowmap2/VERSION
EXTRA_DIST += $(MM2_CSRC) $(MM2_HDRS) third_party/minimap2/LICENSE.txt third_party/minimap2/VERSION \
              $(WM2_CCSRC) $(WM2_DIST) third_party/README.md src/alt/alt_stub.cc			\
              src/alt/mm2_engine.cc src/alt/wm2_engine.cc src/alt/alt_aligner.cc			\
              src/alt/engine_impl.hpp src/alt/alt_internal.hpp
if HAVE_MM2
noinst_LTLIBRARIES = libmm2.la libwm2.la
libmm2_la_SOURCES = $(MM2_CSRC) src/alt/mm2_engine.cc src/alt/alt_aligner.cc
libmm2_la_CPPFLAGS = -DHAVE_KALLOC -DNDEBUG -I$(srcdir)/include -I$(srcdir)/src/alt -I$(srcdir)/third_party/minimap2
libmm2_la_CFLAGS = -O2 -msse4.1 -w
libmm2_la_CXXFLAGS = -std=c++17 -O2 -msse4.1 $(EXTRA_CXXFLAGS)
libwm2_la_SOURCES = $(WM2_CCSRC) src/alt/wm2_engine.cc
libwm2_la_CPPFLAGS = -DHAVE_KALLOC -DNDEBUG -DOMP_PER_READ_THREADS=1 -include $(srcdir)/third_party/winnowmap2/wm2_prefix.h \
                     -idirafter $(srcdir)/third_party/winnowmap2/compat \
                     -I$(srcdir)/include -I$(srcdir)/src/alt -I$(srcdir)/third_party/winnowmap2/src -I$(srcdir)/third_party/winnowmap2
libwm2_la_CXXFLAGS = -std=c++17 -O2 -msse4.1 -w $(EXTRA_CXXFLAGS)
libumdmummer_la_LIBADD = libmm2.la libwm2.la -lz
else
libumdmummer_la_SOURCES += src/alt/alt_stub.cc
endif

library_includedir = $(includedir)/mummer-@PACKAGE_VERSION@

# TODO: remove duplicated header and functionality between jellyfish and thread_pipe
nobase_library_include_HEADERS = include/mummer/sparseSA.hpp			\
                                 include/mummer/fasta.hpp			\
                                 include/mummer/postnuc.hh			\
                                 include/mummer/translate.hh			\
                                 include/mummer/sw_align.hh			\
                                 include/mummer/tigrinc.hh			\
                                 include/mummer/nucmer.hpp			\
                                 include/mummer/mgaps.hh			\
                                 include/mummer/delta.hh			\
                                 include/mummer/sw_alignscore.hh		\
                                 include/mummer/sparseSA_imp.hpp		\
                                 include/jellyfish/circular_buffer.hpp		\
                                 include/jellyfish/cooperative_pool2.hpp	\
                                 include/jellyfish/cpp_array.hpp		\
                                 include/jellyfish/divisor.hpp			\
                                 include/jellyfish/stream_manager.hpp		\
                                 include/jellyfish/whole_sequence_parser.hpp	\
                                 include/mummer/timer.hpp
nobase_library_include_HEADERS += include/mummer/alt_aligners.hpp include/mummer/lastz_parallel.hpp
nobase_library_include_HEADERS += include/mummer/gpu/gpu_backend.hpp		\
                                  include/mummer/gpu/gpu_compat.hpp		\
                                  include/mummer/gpu/sparseSA_gpu_impl.hpp	\
                                  include/mummer/gpu/sw_align_gpu_impl.hpp
nobase_library_include_HEADERS += include/thread_pipe.hpp			\
                                  include/thread_pipe/circular_buffer.hpp	\
                                  include/thread_pipe/cooperative_pool2.hpp	\
                                  include/thread_pipe/divisor.hpp		\
                                  include/thread_pipe/traits.hpp
nobase_library_include_HEADERS +=							\
                                  include/compactsufsort/compactsufsort.hpp		\
                                  include/compactsufsort/const_iterator_traits.hpp	\
                                  include/compactsufsort/said_traits.hpp		\
                                  include/compactsufsort/trsort_imp.hpp			\
                                  include/compactsufsort/compactsufsort_imp.hpp		\
                                  include/compactsufsort/divsufsort_private.h		\
                                  include/compactsufsort/sssort_imp.hpp
nobase_library_include_HEADERS += include/mummer/48bit_index.hpp		\
                                  include/mummer/48bit_iterator.hpp		\
                                  include/mummer/const_iterator_traits.hpp
nobase_library_include_HEADERS += include/mummer/dset.hpp		\
                                  include/mummer/openmp_qsort.hpp	\
                                  include/mt_skip_list/common.hpp	\
                                  include/mt_skip_list/set.hpp		\
                                  include/mummer/redirect_to_pager.hpp

###########
# essaMEM #
###########
bin_PROGRAMS += mummer
mummer_SOURCES = src/essaMEM/fasta.cpp src/essaMEM/mummer.cpp

########
# tigr #
########
bin_PROGRAMS += show-coords show-aligns show-snps show-tiling	\
                show-diff repeat-match annotate combineMUMs	\
                delta-filter
pkglibexec_PROGRAMS += mgaps prenuc postnuc prepro postpro
mgaps_SOURCES = src/tigr/mgaps_main.cc
prenuc_SOURCES = src/tigr/prenuc.cc
postnuc_SOURCES = src/tigr/postnuc_main.cc
show_coords_SOURCES = src/tigr/show-coords.cc src/tigr/delta.cc
show_aligns_SOURCES = src/tigr/show-aligns.cc src/tigr/delta.cc src/tigr/translate.cc
show_snps_SOURCES = src/tigr/show-snps.cc src/tigr/delta.cc src/tigr/translate.cc
show_tiling_SOURCES = src/tigr/show-tiling.cc src/tigr/delta.cc
show_diff_SOURCES = src/tigr/show-diff.cc src/tigr/delta.cc
repeat_match_SOURCES = src/tigr/repeat-match.cc
annotate_SOURCES = src/tigr/annotate.cc
combineMUMs_SOURCES = src/tigr/combineMUMs.cc
delta_filter_SOURCES = src/tigr/delta-filter.cc src/tigr/delta.cc
prepro_SOURCES = src/tigr/prepro.cc src/tigr/translate.cc
postpro_SOURCES = src/tigr/postpro.cc src/tigr/translate.cc

# Obsolete stuff
EXTRA_DIST += src/tigr/gaps.cc

###########
# scripts #
###########
# For each script, generate 2 versions: one with local path, to use
# directly; and one (in .libs/) to use after installation. Similar to
# what LIBTOOLS does.

# List of scripts to install
perl_scripts = mummerplot dnadiff promer delta2vcf nucmer_ori
shell_scripts = exact-tandems
python_scripts = mumsyn mumsyn-gui genoastra
all_scripts = $(perl_scripts) $(shell_scripts) $(python_scripts)
bin_scripts = mummerplot dnadiff promer exact-tandems mumsyn mumsyn-gui genoastra
libexec_scripts = nucmer_ori

# Obsolete stuff
EXTRA_DIST += scripts/run-mummer1.sh scripts/run-mummer3.sh	\
              scripts/mapview.pl scripts/nucmer2xfig.pl

libs_scripts        = $(patsubst %,.libs/%,$(all_scripts))
bin_SCRIPTS        += $(patsubst %,.libs/%,$(bin_scripts))
pkglibexec_SCRIPTS += $(patsubst %,.libs/%,$(libexec_scripts))
noinst_SCRIPTS     += $(all_scripts)
EXTRA_DIST         += $(patsubst %,scripts/%.pl,$(perl_scripts))
EXTRA_DIST         += $(patsubst %,scripts/%.sh,$(shell_scripts))
EXTRA_DIST         += $(patsubst %,scripts/%.py,$(python_scripts))
CLEANFILES         += $(libs_scripts) $(all_scripts)

# Rules to generate the scripts, in .libs and in build directory.
mummername      = $(shell echo mummer | sed '$(transform)')
nucmername      = $(shell echo nucmer | sed '$(transform)')
mgapsname       = $(shell echo mgaps | sed '$(transform)')
prenucname      = $(shell echo prenuc | sed '$(transform)')
postnucname     = $(shell echo postnuc | sed '$(transform)')
preproname      = $(shell echo prepro | sed '$(transform)')
postproname     = $(shell echo postpro | sed '$(transform)')
showcoordsname  = $(shell echo show-coords | sed '$(transform)')
showdiffname    = $(shell echo show-diff | sed '$(transform)')
showsnpsname    = $(shell echo show-snps | sed '$(transform)')
deltafiltername = $(shell echo delta-filter | sed '$(transform)')
repeatmatchname = $(shell echo repeat-match | sed '$(transform)')


script_inst_subst  = sed -e 's,[@]PERL[@],$(PERL),g' \
                         -e 's,[@]VERSION[@],$(PACKAGE_VERSION),g' \
                         -e 's,[@]BIN_DIR[@],$(bindir),g' \
                         -e 's,[@]LIB_DIR[@],$(script_libdir),g' \
                         -e 's,[@]LIBEXEC_DIR[@],$(pkglibexecdir),g' \
                         -e 's,[@]MUMMER[@],$(mummername),g' \
                         -e 's,[@]MGAPS[@],$(mgapsname),g' \
                         -e 's,[@]PRENUC[@],$(prenucname),g' \
                         -e 's,[@]POSTNUC[@],$(postnucname),g' \
                         -e 's,[@]PREPRO[@],$(preproname),g' \
                         -e 's,[@]POSTPRO[@],$(postproname),g' \
                         -e 's,[@]SHOWCOORDS[@],$(showcoordsname),g' \
                         -e 's,[@]SHOWDIFF[@],$(showdiffname),g' \
                         -e 's,[@]SHOWSNPS[@],$(showsnpsname),g' \
                         -e 's,[@]NUCMER[@],$(nucmername),g' \
                         -e 's,[@]DELTAFILTER[@],$(deltafiltername),g' \
                         -e 's,[@]REPEATMATCH[@],$(repeatmatchname),g'
script_local_subst = sed -e 's,[@]PERL[@],$(PERL),g' \
                         -e 's,[@]VERSION[@],$(PACKAGE_VERSION),g' \
                         -e 's,[@]BIN_DIR[@],$(abs_builddir),g' \
                         -e 's,[@]LIB_DIR[@],$(abs_srcdir)/scripts,g' \
                         -e 's,[@]LIBEXEC_DIR[@],$(abs_builddir),g' \
                         -e 's,[@]MUMMER[@],mummer,g' \
                         -e 's,[@]MGAPS[@],mgaps,g' \
                         -e 's,[@]PRENUC[@],prenuc,g' \
                         -e 's,[@]POSTNUC[@],postnuc,g' \
                         -e 's,[@]PREPRO[@],prepro,g' \
                         -e 's,[@]POSTPRO[@],postpro,g' \
                         -e 's,[@]SHOWCOORDS[@],show-coords,g' \
                         -e 's,[@]SHOWDIFF[@],show-diff,g' \
                         -e 's,[@]SHOWSNPS[@],show-snps,g' \
                         -e 's,[@]NUCMER[@],nucmer,g' \
                         -e 's,[@]DELTAFILTER[@],delta-filter,g' \
                         -e 's,[@]REPEATMATCH[@],repeat-match,g'

.libs/%: scripts/%.pl
	@mkdir -p $(dir $@) && $(script_inst_subst) < $< > $@
%: scripts/%.pl
	$(AM_V_GEN)$(script_local_subst) < $< > $@ && chmod a+x $@
.libs/%: scripts/%.sh
	@mkdir -p $(dir $@) && $(script_inst_subst) < $< > $@
%: scripts/%.sh
	$(AM_V_GEN)$(script_local_subst) < $< > $@ && chmod a+x $@
.libs/%: scripts/%.py
	@mkdir -p $(dir $@) && $(script_inst_subst) < $< > $@
%: scripts/%.py
	$(AM_V_GEN)$(script_local_subst) < $< > $@ && chmod a+x $@
# the version of configure.ac is written into the Python scripts: written again when it changes
$(python_scripts) $(patsubst %,.libs/%,$(python_scripts)): Makefile

# Supporting modules
script_lib_DATA = scripts/Foundation.pm scripts/tandem-repeat.awk scripts/dotplot_view.js scripts/mumsyn_gui.html scripts/genoastra_orthology.py
EXTRA_DIST += $(script_lib_DATA)

# Standalone viewer: one HTML file opened in a browser on Windows, macOS or Linux, without installation (dot plot,
# alignment files read in the browser, extraction of sequences), built from these sources and the dot plot page
VIEWER_SRCS = scripts/viewer.html scripts/viewer_core.js scripts/viewer_app.js scripts/build_viewer.py
EXTRA_DIST += $(VIEWER_SRCS)
viewerdir = $(script_libdir)
if HAVE_PYTHON3
viewer_DATA = genoastra-viewer.html
endif
CLEANFILES += genoastra-viewer.html
genoastra-viewer.html: $(addprefix $(srcdir)/,$(VIEWER_SRCS) scripts/dotplot_view.js scripts/mumsyn.py configure.ac)
	$(AM_V_GEN)$(PYTHON3) $(srcdir)/scripts/build_viewer.py --version $(PACKAGE_VERSION) --out $@

#######
# umd #
#######
bin_PROGRAMS += nucmer
YAGGO_BUILT += src/umd/nucmer_cmdline.hpp
nucmer_SOURCES = src/umd/nucmer_main.cc

# CUDA engine, compiled with nvcc and linked into nucmer
EXTRA_DIST += src/gpu/gpu_engine_cuda.cu README_GPU.md README_ALIGNERS.md README_LASTZ_MUMSYN.md \
              gpu_tests/lastz_mumsyn_selftest.sh gpu_tests/gen_synteny_genomes.py \
              gpu_tests/test_loci_oracle.py gpu_tests/tree_alignment_test.py \
              gpu_tests/tree_state_test.py gpu_tests/bpp_chain_test.py \
              ORTHOLOGY.md gpu_tests/orthology_test.py \
              gpu_tests/orthology_hsp.py gpu_tests/orthology_delta.py \
              gpu_tests/orthology_auto.py gpu_tests/orthology_auto_cli.py \
              gpu_tests/orthology_blocks.py gpu_tests/orthology_flanks.py \
              gpu_tests/orthology_cli.py gpu_tests/orthology_truth.py \
              gpu_tests/orthology_mammals.py gpu_tests/orthology_gradient.py gpu_tests/orthology_loss.py \
              gpu_tests/lastz_repeat_test.py gpu_tests/lastz_repeat_frontends.py \
              gpu_tests/lastz_repeat_mammals.py README_LASTZ_REPEATS.md \
              examples/mammals/README.md examples/mammals/README.zh-CN.md \
              examples/mammals/align.py examples/mammals/blocks.py examples/mammals/plot.py \
              examples/mammals/synteny.svg examples/mammals/chr2.svg \
              examples/mammals/tables/summary.tsv examples/mammals/tables/blocks.tsv \
              examples/mammals/tables/chromosomes.tsv examples/mammals/tables/provenance.tsv \
              gpu_tests/gpu_selftest.sh gpu_tests/benchmark.sh \
              gpu_tests/modules_selftest.sh gpu_tests/check_delta_vs_paf.py \
              gpu_tests/gen_test_genomes.py gpu_tests/norm_delta.py \
              gpu_tests/busco_categories_test.py gpu_tests/diff_stats_test.py \
              gpu_tests/gen_unique_genomes.py gpu_tests/unique_test.py gpu_tests/unique_truth_check.py gpu_tests/dotplot_test.py gpu_tests/dotplot_html_test.js \
              gpu_tests/gui_server_test.py gpu_tests/gui_e2e_test.js gpu_tests/ribbon_palette_test.py README_GUI.md \
              gpu_tests/dotplot_seq_test.js gpu_tests/dotplot_view_e2e.js gpu_tests/import_test.py \
              gpu_tests/extract_test.py gpu_tests/extract_batch_test.py gpu_tests/blast_test.py gpu_tests/blast_stub/blastn \
              gpu_tests/blast_stub/makeblastdb gpu_tests/gpu_windows_test.sh gpu_tests/install_gpu_test.sh \
              gpu_tests/cuda_compile_check.sh gpu_tests/cuda_build_check.sh gpu_tests/cuda_stub/cuda_runtime.h \
              gpu_tests/cuda_stub/cudart_stub.c gpu_tests/cuda_stub/nvcc gpu_tests/win_setup_test.py \
              gpu_tests/wsl_launch_test.py gpu_tests/viewer_core_test.js gpu_tests/viewer_e2e.js \
              gpu_tests/server_view_e2e.js gpu_tests/dp_simt_test.cc gpu_tests/gpu_ab_bench.py
# graphical interface: installers and launchers (Windows / WSL2, macOS, Linux)
EXTRA_DIST += gui/install.sh gui/gpu_setup.sh gui/windows/install.bat gui/windows/install-windows.ps1 gui/windows/GenoAstra.bat \
              gui/macos/GenoAstra.command gui/icons/genoastra.svg gui/icons/genoastra.png gui/icons/genoastra.ico \
              gui/windows/setup/setup.ps1 gui/windows/setup/uninstall.ps1 gui/windows/setup/stub.c \
              gui/windows/setup/build-setup.py gui/windows/setup/build-msvc.py gui/windows/setup/setup.rc gui/windows/setup/setup.manifest \
              gui/windows/setup/launcher.c gui/windows/setup/launcher.rc gui/windows/setup/launcher.manifest
GPU_CUDA_DEPS = $(srcdir)/src/gpu/gpu_engine_cuda.cu $(srcdir)/src/gpu/gpu_engine.hpp		\
                $(srcdir)/include/mummer/gpu/gpu_backend.hpp $(srcdir)/include/mummer/gpu/gpu_compat.hpp	\
                $(srcdir)/include/mummer/gpu/sparseSA_gpu_impl.hpp $(srcdir)/include/mummer/gpu/sw_align_gpu_impl.hpp
if HAVE_CUDA
nucmer_LDADD = libumdmummer.la src/gpu/gpu_engine_cuda.$(OBJEXT) $(CUDA_LDFLAGS) $(CUDA_LIBS)
EXTRA_nucmer_DEPENDENCIES = src/gpu/gpu_engine_cuda.$(OBJEXT)
CLEANFILES += src/gpu/gpu_engine_cuda.$(OBJEXT)
src/gpu/gpu_engine_cuda.$(OBJEXT): $(GPU_CUDA_DEPS)
	@$(MKDIR_P) src/gpu
	$(AM_V_GEN)$(NVCC) -std=c++17 -O3 -DNDEBUG $(CUDA_GENCODE) -Xcompiler -fPIC \
	  -I$(srcdir)/include -I$(srcdir) -I. $(CUDA_CPPFLAGS) $(NVCCFLAGS) \
	  -c $(srcdir)/src/gpu/gpu_engine_cuda.cu -o $@
else
nucmer_LDADD = libumdmummer.la
endif

#########
# LASTZ #
#########
# Vendored LASTZ (third_party/lastz, MIT license), installed as mummer-lastz
# (32-bit sequence index build, as upstream lastz_32: targets up to ~4 Gbp),
# and lastz-mt, the multi-threaded LASTZ (parallel worker processes).
# nucmer --aligner lastz runs mummer-lastz workers too.
LASTZ_CSRC = third_party/lastz/src/align_diffs.c third_party/lastz/src/axt.c \
            third_party/lastz/src/capsule.c third_party/lastz/src/chain.c \
            third_party/lastz/src/cigar.c third_party/lastz/src/continuity_dist.c \
            third_party/lastz/src/coverage_dist.c third_party/lastz/src/diag_hash.c \
            third_party/lastz/src/dna_utilities.c third_party/lastz/src/edit_script.c \
            third_party/lastz/src/gapped_extend.c third_party/lastz/src/genpaf.c \
            third_party/lastz/src/gfa.c third_party/lastz/src/identity_dist.c \
            third_party/lastz/src/infer_scores.c third_party/lastz/src/lastz.c \
            third_party/lastz/src/lav.c third_party/lastz/src/maf.c third_party/lastz/src/masking.c \
            third_party/lastz/src/output.c third_party/lastz/src/pos_table.c \
            third_party/lastz/src/quantum.c third_party/lastz/src/sam.c \
            third_party/lastz/src/seed_search.c third_party/lastz/src/seeds.c \
            third_party/lastz/src/segment.c third_party/lastz/src/sequences.c \
            third_party/lastz/src/text_align.c third_party/lastz/src/tweener.c \
            third_party/lastz/src/utilities.c
LASTZ_HDRS = third_party/lastz/src/align_diffs.h third_party/lastz/src/axt.h \
            third_party/lastz/src/build_options.h third_party/lastz/src/capsule.h \
            third_party/lastz/src/chain.h third_party/lastz/src/cigar.h \
            third_party/lastz/src/continuity_dist.h third_party/lastz/src/coverage_dist.h \
            third_party/lastz/src/diag_hash.h third_party/lastz/src/dna_utilities.h \
            third_party/lastz/src/edit_script.h third_party/lastz/src/gapped_extend.h \
            third_party/lastz/src/genpaf.h third_party/lastz/src/gfa.h \
            third_party/lastz/src/identity_dist.h third_party/lastz/src/infer_scores.h \
            third_party/lastz/src/lastz.h third_party/lastz/src/lav.h third_party/lastz/src/maf.h \
            third_party/lastz/src/masking.h third_party/lastz/src/output.h \
            third_party/lastz/src/pos_table.h third_party/lastz/src/quantum.h \
            third_party/lastz/src/sam.h third_party/lastz/src/seed_search.h \
            third_party/lastz/src/seeds.h third_party/lastz/src/segment.h \
            third_party/lastz/src/sequences.h third_party/lastz/src/text_align.h \
            third_party/lastz/src/tweener.h third_party/lastz/src/utilities.h
bin_PROGRAMS += mummer-lastz lastz-mt
mummer_lastz_SOURCES = $(LASTZ_CSRC) $(LASTZ_HDRS)
mummer_lastz_CPPFLAGS = -D_FILE_OFFSET_BITS=64 -D_LARGEFILE_SOURCE					\
                        -Dmax_sequence_index=32 -Dmax_malloc_index=40 -Ddiag_hash_size=4194304	\
                        -DVERSION_MAJOR='"1"' -DVERSION_MINOR='"04"' -DVERSION_SUBMINOR='"61"'	\
                        -DREVISION_DATE='"20260929"' -DSUBVERSION_REV='""'
mummer_lastz_CFLAGS = -O3 -w
mummer_lastz_LDADD = -lm
lastz_mt_SOURCES = src/umd/lastz_mt.cc
lastz_mt_LDADD = libumdmummer.la
EXTRA_DIST += third_party/lastz/LICENSE third_party/lastz/VERSION third_party/lastz/README.upstream.md

#################
# SWIG bindings #
#################
include swig/Makefile.am

#########
# Tests #
#########
include unittests/Makefile.am
include tests/Makefile.am

###################################
# Extra flags in development tree #
###################################
-include $(srcdir)/development.mk
