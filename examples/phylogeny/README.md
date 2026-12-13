# From genome alignments to a species tree

[中文说明](README.zh-CN.md) · [GenoAstra](../../README.md) · [Run script](reproduce.sh) · [Coordinate table](tables/strict-intervals.tsv) · [Newick trees](tables/strict-trees.tsv)

How much does the tree change if we remove windows that also match elsewhere in a genome? This worked example follows the same five mammals from reference alignments through sequence extraction and two phylogenetic analyses. It then searches all five **whole assemblies** for alternatives and refits both trees on two nested subsets.

![X chromosome coordinates and five-mammal tree](chrX.svg)

The drawing shows the original 50 strict loci. Horizontal branch lengths are schematic. Each tick is a window at its own physical position, so nearby ticks can overlap. Orange marks the 15 sequences reverse-complemented to the human orientation. Diamonds mark the original X coordinates of the three loci flagged in at least one search. For example, only searches against rhesus macaque flagged locus 46. The three samples below all recovered the same branching order with mouse as outgroup.

## What changed when we removed questionable windows?

| Set | Loci | Aligned columns | All five A/C/G/T | Variable | Informative | Root τ mean (95% HPD) | Min. A00 ESS |
|---|---:|---:|---:|---:|---:|---|---:|
| Strict X sample | 50 | 51,996 | 47,652 | 11,000 | 606 | 0.04005 (0.03229–0.04863) | 288 |
| Exclude loci with long alternatives | 47 | 48,975 | 44,714 | 10,440 | 560 | 0.05620 (0.04858–0.06333) | 336 |
| Also require all 13 expected matches | 36 | 37,014 | 34,590 | 7,409 | 383 | 0.05513 (0.04678–0.06272) | 365 |

Human and chimpanzee grouped together, then gorilla and rhesus macaque joined in order. Both internal IQ-TREE splits scored 100 in 1,000 ultrafast bootstraps. The BPP A01 maximum-posterior topology had posterior probability 1.000 at the reported precision. IQ-TREE and BPP had unrooted Robinson–Foulds distance 0 in each row. IQ-TREE supplied the starting topology to BPP, and both analyses used the same loci. High support cannot resolve the ancestry of each sampled copy.

A00 estimated divergence parameters (τ) and population-size parameters (θ) on a fixed topology. **The root estimate was sensitive to locus selection.** These are substitution-scaled parameters. The subsets differ in sequence composition and GenoAstra re-estimates default prior scales from the data. This comparison does not isolate a causal effect of duplication.

**Fixed-prior check.** We reran A00 with the same topology and the full-sample priors for all three sets (θ prior `invgamma 3 0.00407`, τ prior `invgamma 3 0.211`). The [root means](tables/fixed-priors.tsv) were 0.04005, 0.05624 and 0.05540, respectively. Removing the three flagged loci shifted the point estimate by 40.4% even under common priors. This is a sensitivity result for one sample, with no calibration in years.

The X chromosome may contain linked loci. For biological inference, replicate across chromosomes, check recombination and linkage, test fixed priors and inspect chain mixing.

[Standard and strict metrics](tables/metrics.tsv) · [Strict A00 parameters, intervals and chain means](tables/strict-A00.tsv) · [Subset trees and statistics](tables/refits.tsv)

## Reproduce the example

Use a **fresh checkout of the main branch** containing this example. The original gpu27 release predates these tutorials. On Linux use Python 3.11+ with assertions enabled, Bash, curl, gzip and GenoAstra 4.0.1-gpu27 built with minimap2. Put `genoastra`, `nucmer`, `delta-filter`, MAFFT, IQ-TREE, BPP, `makeblastdb` and `blastn` on PATH. The runs used MAFFT 7.505, IQ-TREE 2.0.7, BPP 4.8.8 and BLAST+ 2.12.0. The plot alone needs only Python and the checked-in tables.

```bash
# In the root of a fresh GenoAstra checkout
python3 examples/phylogeny/plot.py
bash examples/phylogeny/reproduce.sh

ex=examples/phylogeny
python3 -B "$ex/search.py" . hits --threads 4
python3 -B "$ex/audit.py" "$ex/tables/strict-intervals.tsv" hits stats
diff -u "$ex/tables/screen.tsv" stats/screen.tsv
diff -u "$ex/tables/searches.tsv" stats/searches.tsv
python3 -B "$ex/refit.py" run/phylo stats/screen.tsv refit
python3 -B "$ex/refit.py" run/phylo stats/screen.tsv fixed --fixed-priors
```

1. [reproduce.sh](reproduce.sh) downloads approximately 5 GB of [UCSC archives](tables/assemblies.tsv), checks their MD5s, prepares chromosome X, runs both sampling modes and verifies the 250 strict coordinates. Keep the archives for the full-genome screen. Use a new directory for each run. The script preserves the first run in `standard/` and the strict run in `run/phylo/`.
2. [search.py](search.py) reconstructs the queries from the published coordinates and source DNA. It builds one BLAST database at a time. This step can also run separately with the five named archives in the current directory. [audit.py](audit.py) summarizes the full result files, with one row per search and one row per locus. Inspect any differences before continuing.
3. [refit.py](refit.py) checks the sampled coordinates, keeps the original MAFFT alignments for retained loci and refits IQ-TREE and BPP without resampling. See `refit/*/kept.txt`, `result.json` and `bpp/A00_parameters.tsv`. The last command fits only A00 with shared priors, writing to `fixed/`. Numerical estimates can vary across tool versions and runs.

[Extraction & inference](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/49123551725) · [Full-assembly searches](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/49125872350) · [Subset fits](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/49126382275) · [Fixed-prior check](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/49127593776)

## From FASTA to the 50 loci

The input is a continuous hg38 X chromosome and non-overlapping 250 kb X tiles from panTro6, gorGor6, rheMac10 and mm39. The tiling limits the working set and can interrupt alignments at tile boundaries. Each comparison has human as reference. These four comparisons differ from the [adjacent-species synteny figure](../mammals/README.md). The [command file](reproduce.sh) specifies the minimap2 scoring overrides, `--preset asm20`, `--pairs ref`, `--filter 1` and seed 37.

- Both modes reject multiple **retained** alignment records covering a complete reference window. Standard mode clips deletion endpoints inward. Strict mode requires paired endpoints, allows internal indels and here uses `--max-n-frac 0 --locus-min-gap 1000`.
- [Independent validation](../../gpu_tests/verify_x.py) decodes the filtered delta paths, checks each oriented sequence against FASTA, and checks the ungapped MAFFT sequences, partitions and BPP input. Published positions are **1-based, inclusive** on chromosome X after adding tile offsets. The smallest observed separation was 69,628 bp. All 250 sequences passed. A correct coordinate alone cannot establish orthology.
- For the strict analysis, MAFFT aligned each locus separately. IQ-TREE fitted GTR+G to their concatenation. BPP used two chains per mode, each with 5,000 burn-in iterations followed by 20,000 retained samples taken every two iterations. The standard run used 2,000 burn-in and 5,000 samples per chain. Its minimum ESS of 108 warranted longer runs. The increase in ESS cannot be attributed to filtering alone.
- A variable column has two or more distinct A/C/G/T states among the available bases. A parsimony-informative column has two or more states each present at least twice. There were 10,813 variable columns among the 47,652 complete columns of the strict run.

## Whole-genome copy screen

This is an **additional analysis specific to the example**, outside `genoastra tree`. We searched the 250 oriented sequences before MAFFT against complete assemblies, including non-X chromosomes. Each locus has five self-searches, four human-to-other searches and four returns to human. Of 650 expected placements, 250/250 self, 188/200 forward and 188/200 return met the recovery criteria.

| Strict locus | Observation in the full assemblies | Consequence |
|---|---|---|
| `locus_0007` | The human sequence scored 604 bits at the selected mouse X interval and 920 bits at mouse chr4:83,287,215–83,288,212, both spanning the entire query. | A higher score elsewhere warrants review. It does not identify the ancestral copy. |
| `locus_0025` | The extracted 997 bp mouse sequence also matched chr12:19,982,954–19,983,950 at 98.596% identity across the entire query. | Even a correct self-hit can coexist with a near-identical copy. |
| `locus_0046` | In rhesus macaque the selected sequence also matched chr16:59,460,824–59,461,800 in reverse orientation at 99.898% identity over 977/1,000 bp. | Requiring exact full-length alternatives would miss this signal. |

[Selected BLAST alignments](tables/selected-hsps.tsv) · [650 searches](tables/searches.tsv) · [50 locus decisions](tables/screen.tsv)

**Positive control.** The earlier human window hg38 chrX:108,479,739–108,480,738 was excluded in gpu27. BLASTN independently recovered both known mouse X intervals (5,075,017–5,076,018 and 147,590,185–147,591,186) at 942 bits each. This separate control is excluded from the 650 searches. Compare coordinates between runs because locus identifiers are reassigned after sampling.

**Scoring rules.** [Search settings](search.py) use BLASTN, word size 11, soft DUST masking, E ≤ 1e−10, identity ≥70% and initial per-HSP query coverage ≥50%. A high-scoring segment pair (HSP) is a local alignment. For the audit, query span is the inclusive query interval divided by query length.

- An expected hit spans ≥80% of the query at ≥70% identity, covers ≥80% of the sampled target interval on chrX and has the expected orientation.
- A competing hit in the 47-locus analysis spans ≥80% of the query at ≥80% identity on a primary chromosome, disjoint from the expected interval. The 36-locus analysis additionally requires all 13 expected hits. Eleven more windows lacked sufficient support. All eleven fell short in both human–mouse directions and one also fell short in both human–macaque directions. The 36-locus subset therefore favors windows detectable across distant species. Missing evidence does not establish duplication.
- [audit.py](audit.py) treats numeric chromosomes, 2A, 2B, X and Y as primary in these assemblies. Other records and overlapping hits are logged separately. A dot marks a missing score or location. `best_other_bits` uses the broader 80/70 screen. `other_hsps_*` counts HSPs and `searches_with_other_*` counts searches containing any such HSP. Neither counts distinct genomic copies.
- These exploratory cutoffs are specific to this example. The 80/70, 80/75, 80/80 and 90/80 checks each flagged the same three loci. The 90/95 check missed `locus_0007`. Short, split, masked, divergent or collapsed copies can escape detection. A negative screen is insufficient to certify one-to-one orthology.

## What gpu27 checks

These [release regressions](https://github.com/Wzhennan-icmm/GenoAstra/releases/tag/v4.0.1-gpu27) are separate from the whole-genome copy screen.

| Check | Test outcome |
|---|---|
| Multiple complete matches | Both sampling modes excluded the original human-to-mouse double hit. The [synthetic trials](tables/synthetic.tsv) show where remaining evidence can be incomplete. |
| Indel endpoints | [All eight targeted boundary cases and 12,000 randomized projections](../../gpu_tests/test_loci_oracle.py) agreed with the explicit alignment columns. |
| BPP parsing | A01 and A00 completed with 4.8.8. A separate [11-species test](../../gpu_tests/bpp_many_species.py) verified ten τ and ten θ means for 4.7.0 and 4.8.8. |
| FASTA changes | [Input checks](../../gpu_tests/tree_state_test.py) reject stale inputs. Re-align if a FASTA changes. |
| Concatenated statistics | The [simulated dataset](../../gpu_tests/known_topology.py) recovered 1,011 variable and 392 informative sites. The five-mammal counts above come from a different dataset. |
| Repeat runs | Invalid settings and failed inference preserve the previous tree. A successful replacement retains a backup under `.phylo-previous-*/phylo`. |

## Adapting the workflow to other species

Use the [tree command](../../README.md#sample-shared-loci-and-infer-a-tree) with a reference aligned directly to every assembly. Check the chromosome naming, ploidy, haplotype representation and copy expectations in your data before applying any thresholds. The example scripts intentionally validate these five assemblies and their strict sample.

For a first look at **your own whole-genome run**, substitute the run directory, pair prefix, sequence name and region. Use fresh output names. Verify that each raw pair file you plan to inspect exists, including its actual A/B order.

```bash
test -s comparison/pairs/A__B.delta || exit 1
genoastra extract -o comparison --region A:chr1:100001-101000 \
  --all-hits --fasta filtered.fa --table
genoastra extract -o comparison --region A:chr1:100001-101000 \
  --all-alignments --all-hits --fasta candidates.fa --table
genoastra blast -o comparison --query candidates.fa --task blastn \
  --locus-gap 0 --evalue 1e-10 --dest copy-review -t 4
```

**How to spot a missed copy.** In a [fresh simulated alignment](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/49127986420), we placed a second similar sequence on B chr2. The filtered extraction reported only B chr1 and called it `unique`. Switching to the raw alignments changed the call to `ambiguous`. The [independent search](tables/quick-check.tsv) also recovered B chr2:25,501–26,500 at 97.90% identity over all 1,000 query bases. This example demonstrates how a real second placement can disappear during filtering.

`--all-alignments` falls back to filtered data for a pair if its raw delta is missing. `--all-hits` includes additional counterparts in the export. Inspect raw records as nearby fragments can be combined. The BLAST command searches the genomes in the run. An X-only run cannot examine other chromosomes. A zero locus gap keeps close matches separate when a positive gap divides them. Hit limits still apply. Review the underlying HSPs before interpreting clusters.

1. Cluster redundant reports of the same physical interval. Chain collinear fragments on the same sequence and strand, respecting order, gap size and diagonal consistency. Count the union of covered query bases to avoid double counting.
2. Search each candidate against complete source and target FASTAs in both directions, including copies suppressed by the first mapper. Check whether unique anchors on **both flanks** support the same local synteny. A local top score alone is inadequate.
3. For polyploids, separate alleles and homeologs before enforcing copy number. Use an outgroup and gene-tree reconciliation where possible to test differential loss after genome duplication. See [conserved synteny after duplication](https://pmc.ncbi.nlm.nih.gov/articles/PMC2720179/) and [gene loss and species-tree inference](https://academic.oup.com/sysbio/article/71/6/1348/6605862).
4. Before MAFFT, keep supported loci, set aside conflicting and under-supported cases separately and record why. Compare the retained trees and parameter estimates with the original run. These are recommended checks for new projects. gpu27 does not automate this whole procedure.

### Diagnostic fixtures

```bash
python3 -B examples/phylogeny/copy_audit.py scripts/mumsyn.py
python3 -B examples/phylogeny/evidence.py scripts/mumsyn.py
```

[56 sampler trials](tables/synthetic.tsv) combine seven synthetic cases, two pair orders, two strands and two modes. Both modes rejected two full retained hits. Both accepted a hidden second copy when filtered out, split into two 500 bp records or missing from both delta files. They also accepted two reference locations mapping to one target. Repeated reports of one identical record caused conservative rejection. The [evidence comparison](tables/evidence.tsv) isolates which extra checks reveal each case on simple gapless fixtures. These characterize gpu27, without estimating real-world error rates or implementing a general orthology caller.
