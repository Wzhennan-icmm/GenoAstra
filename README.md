# GenoAstra

**GenoAstra: a unified framework for genome alignment and interactive comparative analysis**

**Featured applications** · [Chromosome synteny](#chromosome-synteny-across-five-mammals) · [From genome alignments to a species tree](#from-genome-alignments-to-a-species-tree) · [Five-mammal tutorial and copy checks](examples/phylogeny/README.md)

[![Five aligned chromosome tracks from rhesus macaque through gorilla, chimpanzee and human to mouse](examples/mammals/synteny.svg)](examples/mammals/README.md)

[Full-size SVG](examples/mammals/synteny.svg) · [Human chromosome 2](examples/mammals/chr2.svg) · [Reproduce this figure](examples/mammals/README.md)

**4.0.1-gpu27** · [中文使用指南](README.zh-CN.md) · [Downloads](https://github.com/Wzhennan-icmm/GenoAstra/releases) · [Example PAF](examples/genoastra-demo.paf) · [License](LICENSE.md)

GenoAstra compares genome assemblies and lets you explore the resulting alignments in a browser. Start with FASTA assemblies or existing alignments, zoom from a genome-wide dot plot to an interval, find its counterparts in other assemblies and export the corresponding sequences. The program records commands, parameters and input checksums alongside the results.

GenoAstra extends [MUMmer 4.0.1](https://github.com/mummer4/mummer) with optional CUDA acceleration for the MUMmer engine, integrated minimap2, Winnowmap2 and LASTZ engines, multi-genome analysis and an interactive viewer. The original `nucmer`, `mumsyn` and `mumsyn-gui` commands remain available.

| What do you have? | Where to start |
|---|---|
| PAF, delta, SAM, BAM or tabular BLAST results | [Open the offline viewer](#try-the-viewer) |
| Two genome assemblies | [Compare a reference and a query](#compare-two-assemblies) |
| Three or more assemblies | [Run pairwise comparisons and plot synteny](#compare-multiple-assemblies) |
| Assemblies for phylogenetic analysis | [Sample shared loci, compare trees and screen for extra copies](examples/phylogeny/README.md) |
| A region of interest | [Map coordinates and retrieve sequences](#map-an-interval) |
| An NVIDIA workstation or server | [Check CUDA and assign GPUs](#use-gpus) |

## Chromosome synteny across five mammals

**Follow human chromosome 2.** The ribbons above it lead to two chimpanzee chromosomes, 2A and 2B. [Zoom in on the three ape assemblies](examples/mammals/chr2.svg) to see their separate paths. Follow the same human chromosome downward to find 21 blocks on seven mouse chromosomes.

GenoAstra aligned the autosomes and X of five UCSC reference assemblies and drew **645 blocks** from four adjacent pairwise comparisons. Each ribbon spans a chain of DNA alignments and can include large gaps, particularly between human and mouse. Dark outlines mark reverse orientation. The tables and code are available in the [worked example](examples/mammals/README.md).

```bash
# Redraw both figures from the checked-in block coordinates with Python 3.9+
python3 examples/mammals/plot.py --out mammal-plots
```

[Full SVG](examples/mammals/synteny.svg) · [Block coordinates](examples/mammals/tables/blocks.tsv) · [Recompute from FASTA](examples/mammals/README.md#recompute-from-fasta)

## From genome alignments to a species tree

**Can the same relationships be recovered after removing loci with competing matches?** GenoAstra sampled 50 shared 1 kb windows on human chromosome X, extracted their counterparts in four other mammals and aligned each locus with MAFFT. IQ-TREE used the concatenated alignment. BPP used the individual loci under the multispecies coalescent.

[![The five-mammal topology with positions and strands of the 50 sampled windows on each X chromosome](examples/phylogeny/chrX.svg)](examples/phylogeny/README.md)

Diamonds mark sampled X positions for loci with an extra hit in at least one assembly. With mouse as the outgroup, human and chimpanzee group together, followed by gorilla and rhesus macaque. In the strict run, all **250 sequences** matched their source FASTAs in the reported orientation. The alignment contained **51,996 columns**, including **11,000 variable sites**.

| Fixed set of loci | Loci | Aligned columns | IQ-TREE vs BPP, unrooted RF | BPP root τ, posterior mean |
|---|---:|---:|---:|---:|
| Strict sampling on X | 50 | 51,996 | 0 | 0.04005 |
| Exclude long alternative hits on primary chromosomes | 47 | 48,975 | 0 | 0.05620 |
| Also recover all expected matches in both directions and in self-searches | 36 | 37,014 | 0 | 0.05513 |

**The topology stayed the same. The parameter estimates changed.** An independent BLASTN screen of the full assemblies flagged three windows for competing matches. Eleven more lacked at least one expected hit under the search criteria. We refitted both methods without replacing excluded loci. RF = 0 means the two trees agree on their unrooted splits. The table uses data-dependent BPP priors. [Holding the priors and topology fixed](examples/phylogeny/tables/fixed-priors.tsv) still shifted mean root τ from 0.04005 to 0.05624 and 0.05540. τ is measured in substitutions per site.

`--strict-loci` checks retained alignment blocks and window endpoints. It cannot certify genome-wide single-copy orthology. The whole-genome screen is a separate, reproducible step in this example. The five X chromosomes provide a linked, single-chromosome demonstration.

**Automatic orthology audit** requires NCBI BLAST+. Check a prior panel without rebuilding the tree, or draw fresh windows with `--loci 200` in place of `--candidates FILE`.

```bash
genoastra orthology -o run --tree-ref Osat --candidates run/phylo/loci.tsv -t 4
```

Replace `Osat` with the original reference. Add `--orthology-fasta NAME=full.fa.gz` for each assembly whose unplaced records were omitted during alignment. The default `auto` audit checks for extra copies across supplied sequences, tests reciprocal placements, verifies the projecting alignment belongs to a synteny chain and checks both flanks. Read `run/orthology/calls.tsv` for individual comparisons and `decisions.tsv` for window decisions. Only putative one-to-one windows are exported as oriented FASTAs.

For filtering before MAFFT, add `--orthology auto` to `genoastra run` or `genoastra tree`. Their default is still `off`. See [methods, replay, thresholds and limitations](ORTHOLOGY.md) for other modes and the limits of inference after duplication and loss.

[Run the tutorial](examples/phylogeny/README.md) · [250 coordinates](examples/phylogeny/tables/strict-intervals.tsv) · [50-locus audit](examples/phylogeny/tables/screen.tsv) · [Trees](examples/phylogeny/tables/strict-trees.tsv) · [Refits](examples/phylogeny/tables/refits.tsv) · [Six gpu27 regression checks](examples/phylogeny/README.md#what-gpu27-checks)

## Try the viewer

Download **GenoAstra-Viewer-4.0.1-gpu27.html** from [Releases](https://github.com/Wzhennan-icmm/GenoAstra/releases) and save the [example PAF](examples/genoastra-demo.paf) as plain text. Open the HTML file locally in a recent browser, then select the PAF file. The viewer runs offline. Computing new whole-genome alignments requires the installed software.

<img src="examples/genoastra-demo.svg" alt="GenoAstra plot of four synthetic alignments. Three segments rise and one slopes down between 480 and 680 kb on the reference." width="510">

**What to look for.** The horizontal axis is the reference and the vertical axis is the query. Three segments run forward. The segment at 480–680 kb on the reference runs in reverse. Zoom in, select that interval and export the current view as SVG, PDF or PNG. A reverse alignment can also reflect contig orientation or an assembly error. Verify the flanking alignments before interpreting a biological inversion.

The example has four synthetic coordinate records and no FASTA or CIGAR. It supports plotting. Base-level mapping needs an alignment path, and sequence export needs the corresponding FASTA files.

You can reproduce the figure and build the standalone viewer directly from the source directory with Python 3, before compiling the aligners.

```bash
python3 scripts/build_viewer.py --out GenoAstra-Viewer-4.0.1-gpu27.html
python3 scripts/genoastra.py import --inspect examples/genoastra-demo.paf
python3 scripts/genoastra.py dotplot examples/genoastra-demo.paf \
  -p demo --formats svg --dot-line 4 --title "GenoAstra | Synthetic assembly comparison"
```

The inspection should report four alignments and `base_level: false`. Open `demo.html` to explore the figure or use `demo.svg` for a static plot.

## Install

### Linux

Download the versioned `genoastra-4.0.1-gpu27.tar.gz` file. The packaged build includes a generated configure script. Use a C++17 compiler, GNU Make, Python 3, Perl and zlib development headers. The integrated minimap2 and Winnowmap2 modules require an x86-64 CPU with SSE4.1. The configure summary lists enabled modules.

```bash
tar -xzf genoastra-4.0.1-gpu27.tar.gz
cd genoastra-4.0.1-gpu27
./configure --prefix="$HOME/genoastra"
make -j4
make install
export PATH="$HOME/genoastra/bin:$PATH"
genoastra --version
command -v nucmer
```

Expect `GenoAstra 4.0.1-gpu27` and the path to the newly installed `nucmer`. Keep this installation ahead of other MUMmer installations in your shell. For a developer checkout, install Autoconf, Automake, Libtool, gettext and Yaggo if you need to regenerate the build files. Run `autoreconf -fi` before configuring in that case.

Alternatively, `bash gui/install.sh` from the source directory installs under `~/genoastra` and creates a launcher. The helper may install system dependencies. Use `--no-deps` to manage these yourself or `--gpu no` to request a CPU build.

### Windows and macOS

- **Windows x64**. The unsigned **GenoAstra-Setup-4.0.1-gpu27.exe** builds the included source in WSL2. Verify the source and SHA-256 before opening it. Installation needs network access for dependencies and can request administrator approval for WSL setup. Launch GenoAstra from its shortcut after setup.
- **macOS**. Extract the archive and run `bash gui/install.sh` from the source directory. Use `GenoAstra.command` or `genoastra gui`. Check which engines the build enables on your CPU.
- **Linux server**. Run `mumsyn-gui --server` and follow its printed SSH forwarding instructions. Open the forwarded local address in your browser. Keep session URLs private.

On Linux, check downloads with `sha256sum -c SHA256SUMS.txt` in the folder containing all release assets. On Windows, use `Get-FileHash -Algorithm SHA256 .\GenoAstra-Setup-4.0.1-gpu27.exe` and compare the digest with its entry in the checksum file.

## Compare two assemblies

Use unique sequence IDs within each FASTA. Put the reference first. The following commands produce `pair.delta`, a tabular coordinate listing, an interactive HTML plot and a static SVG.

```bash
nucmer -t 8 -p pair reference.fa query.fa
show-coords -rclT pair.delta > pair.coords.tsv
genoastra dotplot pair.delta -p pair_plot --formats svg
```

**Choose the engine explicitly when comparing methods.** Bare `nucmer` uses MUMmer. The default for `genoastra run` is minimap2. Use a different output prefix for each method.

| Engine | Example | Interpretation |
|---|---|---|
| MUMmer | `nucmer --aligner mummer -p mum ref.fa qry.fa` | Exact-match anchors, clustering and extension. Optional CUDA support. |
| minimap2 | `nucmer --aligner minimap2 --preset asm10 --paf mm.paf -p mm ref.fa qry.fa` | Assembly comparison with PAF output. Choose a preset appropriate to divergence. |
| Winnowmap2 | `nucmer --aligner winnowmap2 --preset asm20 -p wm ref.fa qry.fa` | Weighted minimizers for investigating repetitive sequence. Verify placement in duplicated regions. |
| LASTZ | `nucmer --aligner lastz -t 8 -p lz ref.fa qry.fa` | Parallel LASTZ worker processes. Work distribution depends on input sequence boundaries. |

`--aligner` chooses a full alignment engine. With the MUMmer engine, `--chain` changes how anchors are linked. For example, `--aligner mummer --chain minimap2-rmq` retains MUMmer anchors and extension. See the [engine guide](README_ALIGNERS.md) for presets and output options.

### Filter repetitive LASTZ seeds

**GenoAstra 4.0.1-gpu27** can suppress frequent target seed words without changing the DNA used for extension. The option is off by default. Rebuild both `nucmer` and the bundled `mummer-lastz` together. The older v4.0.1-gpu26 release assets predate this option.

```bash
nucmer --aligner lastz --lastz-repeat auto -t 1 -p filtered --paf filtered.paf ref.fa qry.fa
```

The filter can reduce matches in duplicated regions. It does not guarantee unique placements. See [thresholds, diagnostics and examples](README_LASTZ_REPEATS.md).

## Compare multiple assemblies

No data yet? Generate a reproducible synthetic pair after installation and inspect the run report.

```bash
genoastra simulate -o toy --size 5M --chroms 4 --seed 1
genoastra run -o toy_run --aligner mummer -t 4 --formats svg A=toy/A.fa B=toy/B.fa
```

To connect adjacent rows in your own data, list the FASTA files in the desired order. This is the standard CLI workflow for three related assemblies. The [five-mammal example](examples/mammals/README.md) uses pair-specific settings and query tiling.

```bash
genoastra run -o ribbons --pairs adjacent --aligner minimap2 --preset asm10 \
  -t 4 -j 1 --color-by chrom --same-scale --orient none --formats svg \
  A=A.fa B=B.fa C=C.fa
```

Open `ribbons/plots/karyotype.svg`. The links represent A–B and B–C. To include the A–C comparison as well, use `--pairs all`. The ribbon view always connects neighboring tracks.

**Synteny ribbon colors.** In the Linux, Windows 11 (WSL2) and macOS GUI, use **桑基图配色** in the multi-genome, import or synteny view. Recolor an existing view and export its SVG without aligning again. Select **区分同名与异名序列** for the four label and orientation classes used in the rice example. See the [rice comparison](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics#synteny-ribbon-palettes).

Use a copy of the results directory (`ribbons-copy` below) and repeat the original filtering, block and ordering options. `plot` rebuilds the block tables and summary as well as the figure.

```bash
genoastra plot -o ribbons-copy --ribbon-palette estuary --color-by label --formats svg
```

The same options work with `run` and `import`. Choose `classic` (default), `estuary`, `meadow`, `dusk`, `clay` or `accessible`. The default `strand` mode uses two colors. The `label` mode adds two for different sequence labels and treats numeric names such as chr01 and 1 as equal. Labels alone do not establish orthology. The `chrom` mode follows the first track's colors through successive tracks, with 8 colors in classic and 12 in the new palettes, then gray.

For three real assemblies, give each one a distinct label. This example compares A–B, A–C and B–C. At most two pairs run concurrently, with up to eight alignment threads per pair. Allow CPU and memory headroom for each worker.

```bash
genoastra run -o comparison --aligner mummer -t 8 -j 2 --formats svg \
  A=A.fa B=B.fa C=C.fa
genoastra plot -o comparison --order A,B,C --same-scale --color-by chrom --formats svg
genoastra dotplot -o comparison --pairs A:B --dot-blocks --formats svg
```

The second command redraws the existing comparison with a common scale. The third focuses on one pair. The karyotype view can reorder and orient sequences for display. Check the original sequence IDs and strands in the tables when reporting events.

| Under `comparison/` | What to inspect |
|---|---|
| `report.html`, `summary.tsv` | Interactive report and pair-level statistics. |
| `plots/karyotype.svg`, `plots/matrix.svg` | Synteny blocks between tracks and pairwise coverage. |
| `pairs/A__B.delta`, `pairs/A__B.filter.delta` | Raw and filtered alignments. The default one-to-one filter can suppress duplicate matches. |
| `pairs/A__B.coords.tsv`, `pairs/A__B.blocks.tsv`, `pairs/A__B.breakpoints.tsv` | Coordinates, block boundaries and candidate breakpoint intervals. |
| `pairs/A__B.run.json`, `run_manifest.json`, `run_steps.tsv` | Commands, input identifiers, run status and resource measurements. |

The display selects sequences by length and defaults to at most 40 per genome. Check the plotted subset and denominator before interpreting coverage. Use `--max-chroms` and the length filters to include more scaffolds when appropriate.

### Sample shared loci and infer a tree

[Five mammals, from FASTA to the final trees](examples/phylogeny/README.md) includes the exact run settings and a separate whole-genome copy screen.

After the reference has been aligned to every other genome, run MAFFT per locus, concatenate the alignments for IQ-TREE and fit the multispecies coalescent with BPP. Install MAFFT, IQ-TREE and [BPP](https://github.com/bpp/bpp/releases) on your PATH.

```bash
genoastra tree -o comparison --tree-ref A --loci 50 --locus-len 1000 \
  --seed 37 --strict-loci --locus-min-gap 1000 --max-n-frac 0 \
  --tree-methods concat,bpp --bpp-mode A01,A00 --bpp-runs 2 -t 4
```

**gpu27 changes default sampling.** If any comparison has multiple filtered alignments covering the whole reference window, GenoAstra skips the window even when identities differ. Endpoints inside deletions move inward to paired columns. `--strict-loci` skips such windows entirely. `--locus-min-gap` applies to each FASTA sequence separately in every genome. Check copy number and linkage independently, especially when comparing haplotypes or polyploids.

Inspect `phylo/loci.tsv`, `phylo/loci/`, `phylo/concat.aln.fa`, `phylo/tree_methods.tsv` and `phylo/bpp/A00_parameters.tsv`. BPP 4.7.0 and 4.8.8 trace headers are supported. Check chain agreement and effective sample sizes before interpreting estimates. Use the default per-locus MAFFT mode for partitions. A failed inference preserves the previous tree. Successful replacements retain the prior directory under `.phylo-previous-*/phylo`. Re-align if an input FASTA checksum changed.

## Map an interval

For the synthetic run, list the counterparts of a 20 kb interval, then export the matching sequence with 2 kb flanks. Region strings use **1-based inclusive** coordinates. FASTA sequence names are case-sensitive.

```bash
genoastra extract -o toy_run --region A:Chr1:100001-120000
genoastra extract -o toy_run --region A:Chr1:100001-120000 \
  --flank 2000 --fasta region.fa --table > region.tsv
```

The FASTA export orients reverse-strand counterparts to match the selected interval. Use `--no-orient` for assembly orientation. For duplicated regions, [compare filtered and raw placements](examples/phylogeny/README.md#adapting-the-workflow-to-other-species). Check that the raw `.delta` exists before using `--all-alignments`. A mapped counterpart alone does not establish orthology.

Have an alignment already? Use `genoastra import --inspect asm.paf` first. For a labeled comparison, run `genoastra import -o imported A:B=asm.paf --genome A=A.fa --genome B=B.fa`. In PAF, A is the target and B is the query. Supply a PAF with a `cg:Z` alignment path for indel-aware mapping. See [comparative analysis](README_LASTZ_MUMSYN.md) for batch BED/GFF3 extraction, MAF import and method comparisons.

## Use GPUs

Enable CUDA when configuring a fresh build. For example, use `./configure --prefix="$HOME/genoastra" --enable-cuda CUDA_ARCH=86` for an RTX A6000, then build and install as above. Choose the architecture for your GPU and a compatible toolkit. Test one device before scaling up.

```bash
nucmer --gpu-info
genoastra gpu-test --devices 0 --json
nucmer --gpu --gpu-devices 0 --gpu-stats -t 8 -p pair_gpu reference.fa query.fa
```

For two devices and multiple pairs, schedule one pair per device.

```bash
genoastra run -o comparison_gpu --aligner mummer --gpu --gpu-devices 0,1 \
  -j 2 -t 8 --formats svg A=A.fa B=B.fa C=C.fa
```

CUDA targets the MUMmer alignment path. The other engines run on CPUs. The reference index may be replicated on each GPU. Inspect warnings and device statistics for CPU fallback before reporting speedups. See [CUDA configuration and checks](README_GPU.md).

## Troubleshooting and reproducibility

| Symptom | Check |
|---|---|
| Unrecognized options | Check `command -v nucmer`, `genoastra --version` and the installed prefix. |
| Missing PNG or PDF | SVG is available directly. Install `rsvg-convert` or CairoSVG for command-line conversion. |
| Missing sequence at an interval | Check FASTA IDs, alignment orientation, CIGAR information and filtering. Inspect raw and filtered alignments separately. |
| Sparse or incomplete display | Check sequence length thresholds and `--max-chroms`. Zoom into individual regions to inspect dense plots. |
| GPU not used | Verify CUDA support with `nucmer --gpu-info`, select `--aligner mummer` and inspect the run log. |

For a paper, record the software version, Git commit, exact commands, parameters, input checksums and any external tools. Preserve the run manifest and logs with the analysis. Review local paths and host details before sharing logs publicly. Please use [Issues](https://github.com/Wzhennan-icmm/GenoAstra/issues) for reproducible reports with a small, shareable example.

## Attribution and source

GenoAstra was developed under the earlier name MUMmer-X. It reads earlier dot-plot sessions and uses a separate installation directory. The upstream [README](README_MUMmer4.md), [Artistic License 2.0](LICENSE.md), [copyright notice](COPYRIGHT) and [acknowledgements](ACKNOWLEDGEMENTS) are retained. Review [third-party code and licenses](third_party/README.md) for component-specific terms. Cite the [MUMmer4 paper](https://doi.org/10.1371/journal.pcbi.1005944) and the engines used in your analyses.

The native Windows installer can be rebuilt using [LLVM](gui/windows/setup/build-setup.py) or [MSVC](gui/windows/setup/build-msvc.py). Further guides cover the [graphical interface](README_GUI.md), [alignment engines](README_ALIGNERS.md), [GPU tests](README_GPU.md) and [multi-genome workflows](README_LASTZ_MUMSYN.md).
