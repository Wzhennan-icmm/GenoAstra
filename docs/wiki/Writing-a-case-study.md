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

Use the same English headings and navigation links as the three published examples. Number the case in the first heading and retain the existing page address when revising a case. Use a descriptive title for each numbered figure and place the legend and data links below the graphic.

```markdown
## Case N · Study title

**Summary.** State the principal result, denominator and most important limitation.

[Study design](#study-design) · [Phylogenetic results](#phylogenetic-results) · [Genome synteny](#genome-synteny) · [Interpretation](#interpretation-and-limitations) · [Reproducibility](#data-and-reproducibility)

[Synteny PDF](...) · [Tree](...) · [Data](...) · [Analysis code](...)

### Study design

Specify the taxa, reference, inclusion rules and role of each tool.

### Phylogenetic results

Give the estimates and support measures, followed by sensitivity tests.

### Genome synteny

[![What the tracks and ribbons show](...)](...)

**Figure N. Descriptive title.** Give the coordinate system, display filters and denominator.

[Vector PDF](...) · [Intervals](...) · [Plotting script](...)

### Interpretation and limitations

Compare the results with a relevant baseline and discuss alternative explanations.

### Data and reproducibility

Link accession versions, checksums, commands, a pinned source and primary references.
Distinguish verification of archived results from a new analysis.

### 中文摘要

An optional Chinese summary can follow the English analysis.
```

### Before publication

- Verify the exact commands and numerical summaries against the linked files.
- Read the exported figures at page width and provide vector files for inspection.
- Use stable links for results. Preserve earlier versions when replacing a case.
- Describe unresolved discrepancies in the results section. Cite original papers and release documentation for external claims.

[Case 1 · Rice](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics) · [Case 2 · Primates](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Case 3 · Reticulate evolution](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution) · [All applications](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Home)
