# Filtering high-frequency LASTZ seeds

[中文说明](README_LASTZ_MUMSYN.md#自动过滤高频种子) · [Implementation](third_party/lastz/src/pos_table.c) · [Tests](gpu_tests/lastz_repeat_test.py)

Use this option when repeated sequences generate many candidate matches. GenoAstra counts seed words in the LASTZ target index and removes overrepresented words before the main seed search. The original target and query bases remain available to the extension algorithm. No repeat library or external k-mer counter is required.

## Quick start

On Linux, use a fresh checkout with the [build dependencies](README.md#install). Git does not preserve modification times. The `touch` commands let Make reuse the generated files shipped with this checkout. Regenerate them instead if you have edited their inputs.

```bash
git clone --depth 1 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
touch aclocal.m4 configure config.h.in Makefile.in
find src tests -name '*_cmdline.hpp' -exec touch {} +
bash configure --prefix="$HOME/genoastra-main" --disable-shared
make -j4
make install
export PATH="$HOME/genoastra-main/bin:$PATH"
nucmer --help 2>&1 | grep -F -- --lastz-repeat
```

Rebuild the tools together from the current source checkout. The earlier v4.0.1-gpu26 release assets do not contain this feature. If you set `MUMMER_LASTZ`, check that it points to the rebuilt `mummer-lastz`. See [installation instructions](README.md#install).

```bash
# Save an unfiltered control
nucmer --aligner lastz -t 1 -p baseline --paf baseline.paf ref.fa qry.fa

# Automatically choose the frequency cutoff from the target
nucmer --aligner lastz --lastz-repeat auto -t 1 -p filtered --paf filtered.paf ref.fa qry.fa

# Run adjacent pairs with a separate cutoff for each target
genoastra run --aligner lastz --lastz-repeat auto --pairs adjacent \
  -t 1 -j 1 -o synteny --formats svg A=A.fa B=B.fa C=C.fa
```

For the graphical interface choose LASTZ and enable **自动过滤 LASTZ 高频种子**. This works for pairwise and multi-genome comparisons. In mixed-engine comparisons only LASTZ receives the option. Switching from the default to an active filter changes the alignment cache key. Pair logs in `pairs/*.log` retain the diagnostics.

| Mode | Effect |
|---|---|
| Omitted or `off` | Preserve standard LASTZ seeding. |
| `auto` | Estimate the cutoff at the 0.9998 quantile of distinct target word frequencies. |
| Number strictly between 0 and 1 | Set the quantile. Smaller numbers can filter more aggressively. |

## Choosing a threshold

The approach borrows the high-frequency word criterion used in GenoAstra's Winnowmap2 integration. LASTZ operates on its own seed index, including spaced seeds, step size and masking. It uses a hard cutoff here. This option does not implement weighted minimizer sampling, guarantee unique mappings or produce a repeat annotation.

For D distinct indexed words, sort the frequencies of those words in ascending order. The cutoff is the value at the one-based rank `max(1, floor(q × D))`. Suppress only words with a count strictly greater than that cutoff. Ties at the boundary are retained. If the index is empty or all counts are equal, no positions are removed. The quantile is over different words. It does not specify a percentage of bases or positions to remove.

Check standard error for `LASTZ seed-quantile`. The report gives the quantile, number of distinct keys (`distinct`), maximum count retained (`cutoff`), number of indexed positions (`positions`) and counts removed (`removed_words`, `removed_positions`). Seed footprints can overlap.

With the filter enabled, target sequences stay together so all workers see the same frequencies. Concurrent workers each need a full target index. Start with one worker on large targets and check memory before increasing concurrency. Counts depend on the selected target and are not interchangeable if the reference and query are swapped.

The bundled native programs accept `--seed-quantile=0.9998`, for example `lastz-mt -t 1 'ref.fa[multiple]' qry.fa --seed-quantile=0.9998 --format=paf`. Do not combine this filter with `--maxwordcount`, `--targetcapsule`, `--segments` or `--infer`. It is designed for nucleotide targets.

## Parallel runs and progress

For a fixed number of query groups, the scheduler minimizes the largest total sequence length in any group. It keeps whole query records in input order. Target grouping and the seed filtering thresholds stay unchanged. A repeat-rich query can still take longer than other groups of the same length.

To log each worker's target group, query group, strand, process ID, completion status and elapsed time, enable diagnostics for the current command.

```bash
GENOASTRA_LASTZ_PROGRESS=1 nucmer --aligner lastz --preset fast \
  --lastz-repeat auto -t 8 --paf run.paf -p run ref.fa qry.fa 2> run.log
```

For the standalone wrapper, use `lastz-mt --mt-verbose`. Progress counts completed jobs. Each worker writes to a temporary file. The merged PAF and delta may remain empty until all workers finish.

The bundled aligner maintains small directories over its original alignment lists. They preserve the order of equal coordinates and skip blocks that cannot overlap the query interval. Long segment lists are indexed on demand. These optimizations do not change the scoring parameters. The extra indexes use memory, and densely overlapping intervals can still require substantial work.

## Validation and limitations

Repeat-only matches can disappear. A low-copy flank can still seed an alignment that crosses a filtered repeat. LASTZ may also report a trivial match to an identical whole target partition independently of the seed filter. Keep an unfiltered control when analyzing recent duplications, paralogs or homeologs. Compare coverage and known copy placements before adopting a setting.

### Human–chimpanzee interval check

The [reproducible interval test](gpu_tests/lastz_repeat_mammals.py) compares UCSC hg38 chr2 `[10,000,000, 10,200,000)` against panTro6 chr2A `[9,600,000, 10,800,000)`. These are zero-based, half-open coordinates. Each mode used one CPU worker and identical `--unmask --notransition --step=5 --nogapped` parameters. This run isolates ungapped seed-and-extend behavior. The target index is specific to this interval.

| Mode | Cutoff | Seed positions removed | PAF rows | Target union (bp) | Query union (bp) | Longest target span (bp) |
|---|---:|---:|---:|---:|---:|---:|
| `off` | — | 0 | 157491 | 199686 | 400020 | 4056 |
| `auto` | 11 | 116 | 155949 | 199686 | 399887 | 4056 |
| `0.99` | 3 | 1634 | 90587 | 199686 | 396224 | 4056 |

Target union counts the bases covered by at least one PAF interval, merging overlaps. It does not measure the fraction of correctly placed bases. The data cover a single locus. Genome-wide performance and mapping accuracy remain untested. [Run log](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48996373165).

The target index contained 39,997 positions and 37,397 distinct seed words. `auto` suppressed 8 words, while `0.99` suppressed 293. The stricter setting reduced the PAF row count by 42.5% and decreased query coverage by 3,796 bp relative to `off`. A separate gapped control with the filter off exceeded the 180-second test limit, so no gapped runtime comparison is available.

Run the synthetic checks from a configured source checkout. The optional third test downloads the UCSC hg38 and panTro6 FASTA archives (~2 GB) and requires Python 3.11+ and curl.

```bash
make -j4 nucmer mummer-lastz lastz-mt delta-filter mumsyn genoastra mumsyn-gui
python3 gpu_tests/lastz_repeat_test.py .
python3 gpu_tests/lastz_repeat_frontends.py .
python3 gpu_tests/lastz_repeat_mammals.py .
```

### Parallelism and extension regression tests

Use the build directory containing `lastz-mt` in place of `.` if needed. The tests use synthetic inputs.

```bash
python3 gpu_tests/lastz_partition_test.py .
python3 gpu_tests/lastz_workers_test.py .
# Linux with GNU-compatible linker. Add -fsanitize=address,undefined
# if the compiler's sanitizer runtimes are installed.
cc -O2 -ffunction-sections -fdata-sections -Wl,--gc-sections \
  -Dmax_sequence_index=32 -Dmax_malloc_index=40 \
  gpu_tests/lastz_order_test.c -lm -o /tmp/lastz-order-test
/tmp/lastz-order-test
```
