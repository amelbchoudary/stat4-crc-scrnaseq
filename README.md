# Does STAT4 in innate lymphocytes shape the immune landscape of colorectal cancer?

Single-cell RNA-seq of tumour-infiltrating immune cells from STAT4 knockout and
wild-type mice, in a chemically induced model of colitis-associated colorectal
cancer.

> **Status.** This repository is a rewrite of the analysis code from my BSc
> Bioinformatics thesis (Sapienza University of Rome, 2024). The code runs and
> is tested; **the results have not been regenerated**, because the raw object
> is not currently available to me. Numbers and figures from the original
> analysis are deliberately not reproduced here — several of them are affected
> by bugs this rewrite fixes, and they need recomputing before they can be
> shown. See [NOTES.md](NOTES.md).

## The question

STAT4 is the transcription factor downstream of IL-12 that drives type 1
immunity — it is what makes an NK cell or an ILC1 produce IFN-γ. Deleting it
should blunt that response. The question is what that does to the rest of the
tumour microenvironment:

> In a mouse model of colitis-associated colorectal cancer, how does loss of
> STAT4 in innate lymphocytes change the composition and activation state of
> tumour-infiltrating immune cells?

The interesting part is indirect. STAT4 is deleted in the innate lymphocyte
compartment, but the clearest transcriptional differences show up in
**neutrophils** — cells in which nothing was deleted. Whatever is happening
reaches them through the tumour environment rather than cell-intrinsically.

## Design

![Three wild-type and three STAT4 knockout mice undergo AOM plus four DSS cycles to induce colitis-associated colorectal cancer; CD45+ cells are sorted from the tumour and sequenced, one sample tag per mouse](docs/images/experimental_design.png)

| | |
| --- | --- |
| **Model** | AOM/DSS-induced colorectal cancer, four DSS cycles |
| **Groups** | 3 STAT4 KO, 3 wild-type littermates |
| **Cells** | CD45+ (all immune cells), sorted from tumour tissue |
| **Platform** | Multiplexed single-cell RNA-seq, one sample tag per mouse |
| **Replication** | The **mouse**, n = 3 per genotype — not the cell |

Three mice per genotype is the fact that constrains every conclusion in this
project. It is enough to find large, consistent differences and not enough to
rule small ones out.

## Pipeline

![Five ordered steps: QC and clustering, annotation, abundance, differential expression, and enrichment; parameters live in config.yml, shared functions in R/, and 80 assertions in tests/](docs/images/pipeline.png)

Each script reads the previous step's object and writes its own outputs, so any
step can be re-run alone.

| Script | What it does |
| --- | --- |
| `scripts/01_qc_cluster.R` | Select the six mice, QC filter, SCTransform, Harmony on genotype, UMAP, clustering |
| `scripts/02_annotate.R` | Conserved markers per cluster, SingleR against ImmGen as a cross-check, apply the manual labels |
| `scripts/03_abundance.R` | Cluster proportions per mouse, Welch t-tests with BH correction, module-score ANOVA |
| `scripts/04_de.R` | KO vs WT differential expression in every cluster, single-cell **and** per-mouse pseudobulk |
| `scripts/05_go.R` | GO biological process enrichment of the up and down gene sets |

Shared functions live in `R/` (`utils.R`, `abundance.R`, `de.R`, `go.R`); all
parameters live in `config.yml`.

## Three decisions that shape the results

**The mouse is the replicate, not the cell.** Cells from one mouse are not
independent observations, so treating 80,000 cells as 80,000 data points gives
p-values that describe sequencing depth rather than biology. Cluster
proportions, module scores and the pseudobulk arm of the DE all aggregate to
one value per mouse before testing. It costs an enormous amount of apparent
significance, and that significance was never real.

**A gene counts as changed only if two tests agree.** The single-cell Wilcoxon
test is sensitive but anti-conservative for the reason above; the DESeq2 test
on per-mouse pseudobulk respects the design but has little power with 3 vs 3.
A gene is reported only if it passes both, with |log2FC| > 0.25 and
BH-adjusted p < 0.05 in each. The resulting lists are short, which is the
honest outcome of this design rather than a problem with it.

**Direction is fixed everywhere.** Every comparison is KO vs WT, so a positive
log2 fold change always means higher in the knockout. The original code
compared in different directions in different places, which made "upregulated"
mean opposite things in different parts of the same figure.

## Running it

Requires R ≥ 4.1. Package versions used for the test run are in
`results/session_info.txt` after any script runs.

```r
# Packages
install.packages(c("BiocManager", "Seurat", "harmony", "dplyr", "ggplot2",
                   "patchwork", "yaml"))
BiocManager::install(c("DESeq2", "glmGamPoi", "clusterProfiler", "enrichplot",
                       "org.Mm.eg.db", "SingleR", "celldex", "multtest", "metap"))
```

```bash
# Tests — no data required, ~1 minute
Rscript tests/run_tests.R

# Full pipeline, from the project root
bash scripts/run_all.sh
```

The tests cover the functions that decide what counts as a changed gene, how
cluster proportions are built, and how clusters are named — the three places
the original analysis went wrong. `tests/test_pipeline_smoke.R` runs the whole
DE path on a small simulated dataset with two genes planted at a known
direction, and checks that they come back called correctly and that the other
798 do not.

## Data

The input object (`data/raw/Scium-CD45-v1_Seurat.rds`) is **not** in this
repository. It is unpublished experimental data belonging to the Immunology and
Immunopathology Laboratory at Sapienza University of Rome, and is not mine to
redistribute. Anyone wanting to reproduce this should contact the lab.

`scripts/01_qc_cluster.R` stops with an explanatory error when the file is
absent.

## Limitations

**Three mice per group.** Every statistical statement here is limited by this.
A cluster proportion that does not differ significantly between genotypes has
not been shown to be equal; it has been shown that 3 vs 3 cannot resolve it.

**Clusters are defined once, across both genotypes.** Cells are clustered
together and then split by genotype, so a cell state that exists only in the
knockout would be absorbed into an existing cluster rather than appearing as a
new one.

**Annotation is manual.** The labels are assigned from conserved markers, with
SingleR as a cross-check rather than as the source. The six neutrophil states
are named after their top marker (Ifit3, Ngp, Ltf, Spp1, Ccl4, Cstb), which is
a description of what they express, not an established nomenclature.

**Harmony is run on genotype.** This corrects for the variable of interest,
which is deliberate — the comparison is within cell type, not between
embeddings — but it means the UMAP cannot be read as evidence about
genotype-driven structure.

**No wet-lab validation.** Nothing here has been confirmed at the protein level
or functionally.

**Mouse model.** AOM/DSS colitis-associated cancer is not sporadic human
colorectal cancer.

## Relationship to the original thesis

The thesis itself (June 2024) is unchanged; this is a rewrite of the code
behind it. The analysis has been restructured from five long exploratory
scripts into five ordered steps plus a tested function library, and ten
substantive bugs have been fixed — five of which affected figures in the final
presentation. Each one is documented, with its effect, in
[NOTES.md](NOTES.md).

## Credits

Thesis supervised by **Professor Giuseppe Sciumè**, co-supervised by
**Dr Mattia Laffranchi**, Immunology and Immunopathology Laboratory, Sapienza
University of Rome. The experimental work — mouse model, sorting, library
preparation — was done by the laboratory; this repository covers the
computational analysis.

## References

- Seurat — Hao Y. *et al.* (2024) *Nature Biotechnology* 42:293–304.
- Harmony — Korsunsky I. *et al.* (2019) *Nature Methods* 16:1289–1296.
- DESeq2 — Love M.I., Huber W., Anders S. (2014) *Genome Biology* 15:550.
- Pseudobulk rationale — Squair J.W. *et al.* (2021) *Nature Communications* 12:5692.
- clusterProfiler — Wu T. *et al.* (2021) *The Innovation* 2:100141.
- SingleR — Aran D. *et al.* (2019) *Nature Immunology* 20:163–172.
- ImmGen — Heng T.S.P., Painter M.W. (2008) *Nature Immunology* 9:1091–1094.
- Neutrophil states in cancer — Ng M.S.F. *et al.* (2024) *Nature Reviews Immunology* 24:101–117.

## Licence

Code: MIT (see `LICENSE`). This does not extend to the experimental data, which
is not included and is not covered by this licence.
