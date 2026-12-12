# Third party code

These libraries are compiled into nucmer to provide the `--aligner minimap2`,
`--aligner winnowmap2` and `--chain minimap2|minimap2-rmq|winnowmap2` options.
LASTZ is compiled as the `mummer-lastz` program, run by `nucmer --aligner lastz`
and `lastz-mt` as parallel worker processes.

| Directory | Project | Version | License |
|---|---|---|---|
| `minimap2/` | minimap2, Heng Li, https://github.com/lh3/minimap2 | see `minimap2/VERSION` | MIT (`minimap2/LICENSE.txt`) |
| `winnowmap2/` | Winnowmap2, Chirag Jain et al., https://github.com/marbl/Winnowmap | 2.03, see `winnowmap2/VERSION` | Public domain (NIH) + MIT for the minimap2 derived code (`winnowmap2/LICENSE`) |
| `winnowmap2/ext/bloom/` | Open Bloom Filter, Arash Partow | | MIT (see file header) |
| `lastz/` | LASTZ, Robert S. Harris, https://github.com/lastz/lastz | 1.04.61, see `lastz/VERSION` | MIT (`lastz/LICENSE`) |

Only the library sources are included (no `main.c`). Changes to the upstream
code:

- `winnowmap2/src/index.c`, `winnowmap2/src/minimap.h`: new function
  `mm_idx_set_downweighted_kmers()` to give the repetitive k-mers in memory
  (computed by nucmer, same definition as `meryl print greater-than
  distinct=0.9998`) instead of the `-W` file, and no crash when no k-mer file
  is given.
- `winnowmap2/src/map.c`: bug fix, `rep_len` was used uninitialized in the
  SV-aware mode when the first stage covers the whole query (random MAPQ and
  `rl:i` tag from one run to the next); now initialized to 0.
- `winnowmap2/wm2_prefix.h` (new, generated): renames every global identifier
  and type of Winnowmap2 with a `wm2_` prefix, so that Winnowmap2 (a fork of
  minimap2 with the same API names) and minimap2 can be linked into the same
  program. `winnowmap2/build/*.cc` compile the Winnowmap2 `.c` files as C++,
  as upstream does.
- minimap2 and Winnowmap2 are compiled with `-msse4.1` without the SSE2 / SSE4.1
  runtime dispatch: an x86-64 CPU with SSE4.1 is required (any CPU since 2008).

GenoAstra builds the bundled LASTZ as `mummer-lastz` using the upstream
`lastz_32` index size (targets up to about 4 Gbp). GenoAstra modifies
`lastz/src/lastz.c`, `lastz.h`, `pos_table.c` and `pos_table.h` to support
the optional [distinct seed-word frequency filter](../README_LASTZ_REPEATS.md).
The filter is disabled by default. The original MIT license is retained.

Please cite minimap2, Winnowmap2 and LASTZ when you use these options:

- Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34:3094-3100.
- Li, H. (2021). New strategies to improve minimap2 alignment accuracy. *Bioinformatics*, 37:4572-4574.
- Jain, C. et al. (2022). Long-read mapping to repetitive reference sequences using Winnowmap2. *Nature Methods*, 19:705-710.
- Jain, C. et al. (2020). Weighted minimizer sampling improves long read mapping. *Bioinformatics*, 36:i111-i118.
- Harris, R.S. (2007). Improved pairwise alignment of genomic DNA. Ph.D. Thesis, The Pennsylvania State University.
