## Writing a GenoAstra case study

Use English for every new Wiki page. Readers should be able to install the software, run the example and interpret the figures in English. Chinese text is welcome alongside the English material. Keep commands, file names and numbers identical across languages.

### Start with the result

Open with the biological question and a measured result. Give the sample size, reference and unit. State the most important limitation in the same section. Put a figure or a compact table before implementation details.

For example, “Among 42 species present in both trees, the 256-window estimate recovered 39 of 39 internal splits. Thirteen other species were outside the comparison.”

### Make the example runnable

1. Link to a tagged release or an immutable source commit. Report external tools and their versions. Identify which calculations GenoAstra performs.
2. Provide accession versions, inclusion rules and a small input manifest. Use public identifiers and transferable paths.
3. Show the minimum working commands in a fenced shell block. Distinguish a quick check of saved results from a complete rerun. Describe compute needs when a full run is expensive.
4. Give expected output names, units, coordinate conventions, thresholds and checksums. Include a plain-text tree or coordinate table with every quantitative plot.
5. Explain what was excluded, how missing records were handled and what makes a run fail. Include seeds when they affect the result.

### Compare evidence on equal terms

For trees, state how taxa were matched and when trees were pruned or rerooted. Use the same leaves for each distance calculation. Separate support for a split from the frequency of an entire topology. Report each chain, any disagreement and the effect of changing the loci.

For chromosome plots, identify the reference, target, sequence set and scale. Document display sorting, reversals, binning and the fraction of matches shown. Distinguish a block's span from the bases directly aligned. Link to the original sequence identifiers.

For benchmarks, disclose shared samples, reused loci and dependence on the same reference. Identify the comparator, its source and the denominator. Reserve claims of improved accuracy for an evaluation with a defensible truth set.

### Reusable outline

A short page can combine these sections. Keep the names of tools and output files searchable.

```markdown
## Biological question and study system

Give the principal measurement and the main limitation in two sentences.

[Inputs](...) · [Results](...) · [Source](...)

### Run the example

List the software versions, accession manifest and shortest tested command.

### Read the output

![Description of the measured result](...)

Explain the axes, units, thresholds, missing data and links to underlying values.

### Evaluate robustness

Compare against an explicit baseline. Describe failures, alternative explanations
and which conclusions require additional samples.

### Data and references

Link the archived commands, logs, checksums, primary papers and previous revision.
```

### Before publication

- Verify the exact commands and numerical summaries against the linked files.
- Read the exported figures at page width and provide vector files for inspection.
- Use stable links for results. Preserve earlier versions when replacing a case.
- Describe unresolved discrepancies in the results section. Cite original papers and release documentation for external claims.

[Primate phylogenomics](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Rice phylogenomics](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics) · [All applications](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Home)
