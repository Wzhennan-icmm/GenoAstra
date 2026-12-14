# Screening candidate orthologous intervals before alignment

A one-to-one filtered delta can hide secondary placements. An ambiguous window can then appear unique and enter a concatenation or gene-tree analysis. GenoAstra can search for competitors in the underlying sequences before writing any input for MAFFT. It drops an entire multi-species window if one taxon fails. It never substitutes a different copy, fills a missing taxon or resamples rejected windows.

## Running the screen

Install NCBI BLAST+ (`makeblastdb` and `blastn`) alongside the usual tree dependencies. Given an existing alignment directory with reference-to-query comparisons, run

```bash
genoastra tree -o run --tree-ref Osat --outgroup Lper \
  --loci 100 --locus-len 1000 --locus-min-gap 10000 --seed 37 --max-n-frac 0 \
  --orthology flanked --orthology-min-loci 10 \
  --min-block 100000 --block-gap 250000 --flank-bp 1000 --flank-radius 50000 \
  --tree-msa locus --tree-methods concat --iqtree-model GTR+G --bootstrap 1000 -t 4
```

The same options work with `genoastra run`. Use the assembly labels and reference of your own run. If you aligned only nuclear chromosomes, add one `--orthology-fasta NAME=full.fa.gz` per larger assembly. The screen searches all supplied records, including unplaced contigs. By default it sees only the FASTA supplied for the original alignment. Every aligned record must occur once under the same ID with identical sequence in its superset. Case and wrapping can differ. Record boundaries, names and sequence content must agree. No tiled-to-whole coordinate conversion is attempted.

| Mode | Required evidence for every species |
|---|---|
| `off` | Default behavior. No added dependencies. |
| `reciprocal` | Strict endpoint projection, no qualifying alternative in the self, forward or return searches, and recovery of each expected interval. |
| `synteny` | Reciprocal checks plus compatible block spans and strand in every reference comparison. |
| `flanked` | Synteny checks plus local, order-consistent paired sequence on both sides. |

Use `synteny` or `flanked` for well-assembled genomes. Short contigs, real rearrangements, diverged genomes and fragmented alignments may have little two-sided context. Inspect rejected windows before deciding whether `reciprocal` is appropriate. Chromosome names need not match across species. The example thresholds are starting points. They have no universal interpretation as evolutionary cutoffs.

## Selection algorithm

1. Sample the same non-overlapping candidates as `--strict-loci`. Both reference endpoints must project to paired bases and the full window must have a unique retained projection. `--loci` is the number requested **before** the new checks. Use a fixed seed to compare conditions.
2. Re-read the entire specified assembly and validate the oriented source sequences. Build a temporary BLAST database for one target at a time. For *S* taxa each candidate has *3S − 2* query–target searches, consisting of *S* self searches and *S − 1* searches in each direction between the reference and the other taxa. No best-hit shortcut is used. BLAST is heuristic. The subject limit covers all FASTA records.
3. Search with BLASTN, word size 11, E-value ≤ 1e-10, DUST soft masking, identity ≥70% and query coverage ≥20% per high-scoring segment. Normalize reverse coordinates. Combine segments only on one target record and strand, with increasing starts and ends on both axes. Each join allows gaps ≤20%, overlap ≤5%, and a gap difference ≤15% of query length. Dynamic programming retains non-dominated coverage pairs at each endpoint. Aligned spans count once, with no credit for inter-segment gaps.
4. An expected match must recover the predicted strand and cover at least `--orthology-coverage` percent of **both** the query and expected target interval (default 80, range 50–100). A competitor covers this fraction of the query elsewhere with at least `--copy-identity` percent identity in each segment (default 80, range 70–100). To catch tandem copies extended at their edges by BLAST, a competing segment may overlap the selected interval by at most 20% of the shorter span. Chains cannot bridge the two sides of the selected interval. Full self recovery is checked at the sequence level when reading FASTA. An expected BLAST hit is also required.
5. In synteny modes, rebuild collinear chains directly from the verified filtered delta using the active block parameters. Check that one compatible block contains the complete intervals on both axes with the expected orientation. This tests block envelopes. Unaligned gaps may occur within them.
6. In flanked mode, clip gap-free aligned runs to the intersection of the two neighborhood ranges on both axes. Sum the maximum weight of strictly ordered, disjoint pieces per side. The weight is the count of paired base columns including mismatches. A single alignment extending outside the window can contribute external columns. Require at least `--flank-bp` (default 1,000) on **each** side within `--flank-radius` (default 50,000 bp). Contributions from the selected window, gaps, overlapping pieces and other contig pairs cannot inflate the count.
7. Retain original IDs for accepted windows. Only these enter per-locus or concatenated MAFFT and all downstream methods. Below `--orthology-min-loci` (default 1) inference stops before MAFFT, with diagnostics in the reported staging directory. A previous successful tree is left in place. A minimum of one is an execution threshold, not a recommendation for inference.

## Auditing a run

All coordinates are 1-based inclusive. See `phylo/orthology/` for

| File | Interpretation |
|---|---|
| `candidates.tsv` | Original projections before selection, with stable IDs. |
| `searches.tsv` | Each query, expected interval, recovery statistics and one example competing location with strand and minimum segment identity. A witness is not a genomic copy count. |
| `screen.tsv`, `screen.json` | Per-window sequence calls, BLAST version, options and record counts. The field `other_unplaced` denotes records in a supplied superset outside the original aligned FASTA. |
| `block_context.tsv`, `flanks.tsv` | Per-comparison block and left/right evidence when the corresponding modes are enabled. |
| `decisions.tsv` | First exclusion reason in order of precedence, `competing`, `unsupported`, `no_block`, `weak_flanks`, or `kept`. Other columns preserve overlapping failures. |
| `summary.json` | Candidate count, settings, rejection totals and final size. The published `phylo/tree.json` also records provenance of additional FASTAs. |

## Validation and limits

Run the following checks from the source checkout. The simulated searches require BLAST+. Put GenoAstra's `nucmer` and `delta-filter` on PATH for the differential-loss experiment. The final command also needs an installed build with the minimap2 backend plus MAFFT and IQ-TREE 2.

```bash
for test in orthology_test orthology_blocks orthology_flanks orthology_truth orthology_gradient
do
  python3 -B "gpu_tests/$test.py"
done
python3 -B gpu_tests/orthology_loss.py
python3 -B gpu_tests/orthology_cli.py "$(command -v genoastra)"
```

The constructed tests separate detectable duplicate placements from ancestry. When ancestral paralogs are differentially lost, each genome can contain just one remaining match at a different ancestral locus. Sequence checks alone can pass such windows. Even conserved neighborhood evidence may be uninformative after whole-genome duplication. With polyploid, phased or redundant assemblies, define the biological unit of comparison first and use independent gene-family or subgenome evidence for ambiguous cases. These checks favor rejection of ambiguity over automatic ortholog assignment. They do not classify haplotigs, establish duplication events or guarantee one-to-one descent.

### Differential-loss stress test

For a reproducible check of failure modes, `orthology_loss.py` uses 50 preselected 1 kb windows in three simulated assemblies. It aligns the assemblies with nucmer and delta-filter, checks that all prescribed intervals are covered and runs BLAST+, block and flank checks on those candidates. Blocks must span at least 5 kb. Each side needs 1,000 paired bases. A disrupted side keeps a 100 bp matching margin. The table shows numbers **retained** per ten windows, not an accuracy estimate for real species.

| Simulated relationship | Reciprocal | Synteny | Flanked |
|---|---:|---:|---:|
| Same locus, both sides conserved | 10 | 10 | 10 |
| Same locus, one side rearranged | 10 | 10 | 0 |
| Different ancestral copies, neither side conserved | 10 | 0 | 0 |
| Different ancestral copies, one side conserved | 10 | 10 | 0 |
| Different ancestral copies, both sides conserved | 10 | 10 | 10 |

Two-sided filtering removes the one-sided paralogs in this construction, but also rejects the rearranged orthologs. A copied block with both flanks conserved still passes. For phylogenies, predefine the main filter and compare nested sets with stable locus IDs. Report any sensitive splits instead of choosing cutoffs to obtain a preferred tree.
