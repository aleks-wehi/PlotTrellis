# PlotTrellis

Pay the setup once, not per figure. One text file describes your experiment. Every gene
thereafter is a few clicks or lines of R from a clean, fair figure, perfect for exploring your data.
Share the file, and your lab can make their own.

## Quick quick start

Copy [this prompt](https://aleks-wehi.r-universe.dev/articles/PlotTrellis/quick-quick-start.html)
into an AI chat. It has all the information and common misconceptions to
get you to your first figure asap.

## What you need

- R 4.5 or later, on Linux or macOS (Windows cannot read bigWig files).
- Processed files: bigWig, Salmon output, junctions, Hi-C, peaks. See
  [Input data](https://aleks-wehi.r-universe.dev/articles/PlotTrellis/inputs.html).
- GENCODE or Ensembl GTF (genomic + transcript annotation)

## Install

Installing from scratch takes about 45 minutes:

```r
install.packages("BiocManager")
install.packages("PlotTrellis", repos = c("https://aleks-wehi.r-universe.dev",
                                          BiocManager::repositories()))
```

## Start

```r
BiocManager::install("org.Mm.eg.db", update = FALSE)   # mouse gene names
library(PlotTrellis)
run_plottrellis(project_dir = "PlotTrellis-example", samples_txt = pt_example())
```

This opens the bundled mouse example in the app. The
[Quick Start](https://aleks-wehi.r-universe.dev/articles/PlotTrellis/PlotTrellis.html) gets
you from there to viewing your own data, in the app or in R.

To cite PlotTrellis: [doi.org/10.5281/zenodo.25773207](https://doi.org/10.5281/zenodo.25773207).

Found a bug? See [CONTRIBUTING.md](https://github.com/aleks-wehi/PlotTrellis/blob/main/CONTRIBUTING.md).

---

**AI use.** PlotTrellis was built with AI coding assistants (Claude, Anthropic). Most of the
code, tests and documentation were drafted by the assistant and directed, reviewed and tested
by the author.
