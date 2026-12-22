# Primate gene trees and conflicting species histories

[GenoAstra case study](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Results](results) · [Checksums](results/SHA256SUMS) · [60 taxa and occupancy](results/data/sixty/taxa.tsv) · [Added assemblies](results/data/sources.tsv)

This directory accompanies the 60-assembly analysis. GenoAstra projects syntenic loci, handles trees and renders the figures. IQ-TREE estimates gene trees and concatenation trees and computes concordance factors. ASTRAL-III estimates unrooted species trees. BPP samples species trees under the multispecies coalescent (MSC) and parameters conditional on specified MSC and introgression (MSci) histories.

## Reproduce the figures and audit the tables

Start in the repository root on branch `examples/primate-55`. The stored reports, including failed diagnostic screens, are sufficient to redraw the figures. The optional last commands repeat the model diagnostics from the full parameter traces. You can unpack the unthinned artifact into audit/PrimateConflict before running the replay commands. The replay script regenerates missing samples and can take many hours. Use a new working directory to avoid reusing results from an earlier fit.

```bash
d=examples/primates/conflict
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install numpy==1.26.4 scipy==1.14.1 arviz==0.21.0 xarray==2024.11.0 pandas==2.2.3 matplotlib==3.9.3
export OPENBLAS_NUM_THREADS=1
(cd "$d/results" && sha256sum -c --quiet SHA256SUMS)
mkdir audit
for z in "$d"/results/*.zip; do unzip -q "$z" -d audit; done
for h in audit/PrimateConflict/*.sha256; do (cd audit && sha256sum --quiet -c "PrimateConflict/$(basename "$h")"); done
s=audit/PrimateConflict
python3 "$d/evidence.py" "$s"
python3 "$d/sharing.py" "$s"
python3 "$d/plot_diagnostics.py" "$s"
python3 "$d/scaffold.py" "$s"
python3 "$d/replicate.py" "$s"
for name in tree sharing diagnostics; do
    rsvg-convert -f pdf "$s/figures/$name.svg" -o "audit/$name.pdf"
    rsvg-convert -w 3200 "$s/figures/$name.svg" -o "audit/$name.png"
done
python3 "$d/reference60.py" "$s/trees" "$s/tables"
python3 "$d/matched.py" "$s/local"
python3 "$d/monitor.py" "$s/local/extended/fit" audit/extended
python3 "$d/full_report.py" "$s/global"
# Optional. Regenerates missing A00 trajectories using the archived input files.
python3 "$d/replay_a00.py" "$s"
python3 "$d/network_report.py" "$s/models/initial/fit" audit/initial
python3 "$d/network_report.py" "$s/models/long/fit" audit/long --long
python3 "$d/network_report.py" "$s/models/extra/fit" audit/extra --extra
python3 "$d/network_report.py" "$s/models/followup/fit" audit/followup --followup
```

For a full refit, install Python 3.12, NumPy and the diagnostic packages above, OpenJDK, minimap2 2.26, IQ-TREE 2.0.7, BPP 4.8.7, libRSVG, git, curl, unzip and standard Linux build tools. The run uses Ubuntu 24.04. [get_astral.sh](get_astral.sh) checks the pinned ASTRAL-III 5.7.8 archive. [rebuild.sh](rebuild.sh) lists the steps serially. We executed independent panels and chains in parallel on separate runners. The script downloads the original public assemblies, reuses the earlier checked alignments, and requires substantial time and disk space. To repeat the previous selection as well, follow the [validation](../validation) and [multispecies](../multispecies) workflows. The full BPP analysis reads the earlier control files only for their input settings and two initial trees.

```bash
bash examples/primates/conflict/rebuild.sh ../primate-refit
```

For one BPP replicate, unpack the main archive, choose an existing control, and copy its parent inputs into a clean run directory. For example, the following command fits a single southern baboon triplet, with all paths relative to the repository root until the final subshell.

```bash
x=audit/PrimateConflict/local/triplets/fit/south_A
mkdir -p audit/rerun/C1
cp "$x"/{loci.phy,imap.txt} audit/rerun/
cp "$x/C1/bpp.ctl" audit/rerun/C1/
(cd audit/rerun/C1 && bpp --cfile bpp.ctl)
```

## What each archive contains

- **PrimateConflict.zip** contains the five extra assembly records, four expanded alignments, nine tree analyses, site-pattern counts and sensitivities, local topology-only traces and the controls and alignments for local BPP and A00 tests. **FullPanel.zip** contains the matched 55-species runs, their controls and the scaffold. The two earlier releases supply the original full-panel and subgroup data. The main 384 loci and the new local 88-locus replicates serve different purposes.
- **HoldoutTrees.zip** contains the two large test alignments, locus IDs and trees. The site-pattern counts for each window are in the main archive. The two clades can use the same reference coordinates. Their total of 20,234 is a count of panel-by-window analyses.
- **A00_plot_samples.zip** preserves every 50th retained parameter draw for plotting. All diagnostic estimates use every draw. To keep the unthinned scalar traces out of git history we preserved them as a [time-limited Actions artifact](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/51108864195) with a requested 90-day retention period. GitHub may require sign-in. Unpack this artifact directly into `audit/PrimateConflict/` and check `unthinned.sha256` from there. Controls and [trace hashes](results/tables/traces.tsv) are permanent in the case directory. The reports include every sampled scalar, the chain-specific 2.5%, 50% and 97.5% quantiles and a joint diagnostic flag.
- **[tables](results/tables)** contains readable summaries, taxon-pruned comparisons, per-branch concordance factors and the conservative [55-tip scaffold](results/tables/scaffold55.nwk). ASTRAL and concatenation Newicks in this directory tree use species codes. ASTRAL internal labels are local posterior probabilities. The archived IQ-TREE output also preserves the ML branch lengths.
- **[local](results/local)** and **[global](results/global)** contain separate diagnostic tables. The first 40,000 draws from the 200,000-draw integrated runs are a length control. They are not additional chains. For three species only the rooted RF comparison is informative. In two-chain subsets of the full fits, the C1 and C2 columns in clades.tsv are the first and second runs of that subset. See chains.tsv for the original run identifiers.

## Design and interpretation

### Assembly and locus filters

The [original panel](../panel.tsv) and [five additions](additional.tsv) identify the public accessions. The 52,856 queries passed human self-mapping. Mappings of the five new genomes were checked against the same 3 kb queries after verification of file size and NCBI MD5. A 900 bp central segment was projected to GRCh38 and insertions relative to the reference were omitted. Missing data in new tips could not change any of the original 55 rows or 343,199 columns. The holdout sampling excluded starts within 70 kb of 3,063 previous starts. Human genomic anchors had to be supported by at least 12 chromosome-scale assemblies in the previous chaining analysis. Complete clade-specific loci were spaced by at least 140 kb on each of 22 reference autosomes. These filters enrich for mappable conserved regions. They cannot guarantee orthology, free recombination between windows or absence of recombination within them.

### Tree uncertainty and quartet imbalance

For each informative window IQ-TREE used HKY with 1,000 SH-aLRT replicates and retained identical sequences. We excluded windows lacking a parsimony-informative column and removed taxa with no called bases. The second ASTRAL run contracts internal edges below 50% SH-aLRT or at most 10⁻⁶ substitutions per site, then drops completely unresolved trees. The ASTRAL artificial pendant root was suppressed before scoring unrooted branches. The IQ-TREE calculations use raw locus trees for gCF and the original alignment for parsimony sCF, with up to 200 sampled quartets per branch. Read the reference column before comparing percentages. The smaller side of a split identifies the branch. Gene-tree discordance includes estimation error. The order of q2 and q3 is not matched to gDF1 and gDF2.

The guide quartet is ((P1,P2),P3),O. Positive D denotes excess P2–P3 sharing. Only biallelic 2:2 sites contribute. The exact chromosome sign-flip test assumes independent, sign-symmetric chromosome scores. We report delete-one-chromosome jackknife SE and the two-sided sign-flip test separately. Holm adjustment uses all 28 Q tests or all 30 E tests within each analysis. For the guide-robust test, take the maximum of the three unadjusted sign-flip P values for a trio before Holm correction. Sensitivities are separate analyses, without a single experiment-wide adjustment across all analyses. Gene-tree tests use the same sign-flip test on counts of the two discordant resolutions per chromosome. The raw and collapsed gene trees, site tests and E panel share data. Agreement among them is a consistency check. The E tests change the taxon mask and reuse holdout sequence.

### BPP topology diagnostics

[monitor.py](monitor.py) validates the starting state and drops it before counting rooted topologies. The saved traces exclude ages and population sizes. The main screens describe topology only. The maximum chain gap and maximum half shift include clades attaining frequency at least 0.05 in any chain. A clade is monitored for mixing if its minimum frequency is also at most 0.95. For these binary indicators we use ordinary split R-hat and ArviZ bulk ESS. A screen passes when rooted modes agree, both maxima are at most 0.05, all monitored indicators change in each chain, all split R-hat values are below 1.01 and all bulk ESS values are at least 400. Thresholds are operational criteria. A fixed trajectory or a concentrated posterior with no monitored variable clade is labeled separately. Rare modes can be missed. The clade tables include additional clades reaching 0.01.

All 55-species fits use the same 216 loci, starts and prior settings as the earlier 216-locus case. C1 and C2 use SNL probability 0.4. C3 and C4 use 0.1. We changed the random seeds between the two proposal pairs, so this is a sensitivity comparison. Each chain has an exactly matched seed and start across explicit sampling and analytic integration of θ under the same inverse-gamma prior. The descriptive scaffold keeps an unrooted edge only if it occurs in all nine matched tree estimates (three methods on three panels) and in at least 95% of each of the eight full chains. This is an intersection with unresolved nodes, without posterior support labels. It is not a pooled BPP consensus.

### ILS and introgression models

[network.py](network.py) fits specified three-species histories using A00. Under a fixed MSC history ((A,B),C), each posterior draw implies a probability of either discordant genealogy of (2/3) exp[−2(τR−τS)/θS] in total. This assumes the standard neutral MSC without gene flow. The observed quartet discordance also includes tree estimation and outgroup uncertainty. Do not subtract one from the other to estimate migration.

Forward denotes C to B and reverse denotes B to C. The prior sensitivity uses Beta(1,4) in the forward model instead of Beta(1,1). The analyses use two initial chains with 20,000 saved draws, four 80,000-draw chains for the 12 pulse models and one difficult null, then four 200,000-draw chains for each of the four pulse models that still failed. Q18 and Q18alt are post hoc checks under two candidate sister pairs, each with four 80,000-draw chains per model. For each fit all scalar rank-normalized R-hat values must be below 1.01 and both bulk and tail ESS must be at least 400. Inspect pass_all as well as pass_parameter. No likelihood ratio, Bayes factor or direction probability was estimated. A continuous prior excludes a point mass at zero. The posterior mean of φ under a specified pulse cannot establish the presence of a pulse.
