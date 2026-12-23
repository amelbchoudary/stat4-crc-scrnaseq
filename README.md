# Does STAT4 in innate lymphocytes shape the immune landscape of colorectal cancer?

Single-cell RNA-seq of tumour-infiltrating immune cells from STAT4 knockout and
wild-type mice, in a chemically induced model of colitis-associated colorectal
cancer.

This was my BSc Bioinformatics thesis, supervised by **Professor Giuseppe
Sciumè** in the **Department of Molecular Medicine, Sapienza University of
Rome**, co-supervised by **Dr Mattia Laffranchi**, and defended in June 2024.

## The question

STAT4 is the transcription factor downstream of IL-12 that drives type 1
immunity — it is what makes an NK cell or an ILC1 produce IFN-γ. Deleting it
should blunt that response. What I wanted to know is what that does to the
rest of the tumour microenvironment:

> In a mouse model of colitis-associated colorectal cancer, how does loss of
> STAT4 in innate lymphocytes change the composition and activation state of
> tumour-infiltrating immune cells?

The interesting part turned out to be indirect. STAT4 is deleted in the innate
lymphocyte compartment, but the clearest transcriptional differences I found
were in **neutrophils** — cells in which nothing was deleted. Whatever is
happening reaches them through the tumour environment rather than
cell-intrinsically.

## Design

![Three wild-type and three STAT4 knockout mice undergo AOM plus four DSS cycles to induce colitis-associated colorectal cancer; CD45+ cells are sorted from the tumour and sequenced, one sample tag per mouse](docs/images/experimental_design.png)

| | |
| --- | --- |
| **Model** | AOM/DSS-induced colorectal cancer, four DSS cycles |
| **Groups** | 3 STAT4 KO, 3 wild-type littermates |
| **Cells** | CD45+ (all immune cells), sorted from tumour tissue |
| **Platform** | Multiplexed single-cell RNA-seq, one sample tag per mouse |
| **Replication** | The **mouse**, n = 3 per genotype — not the cell |

Three mice per genotype is the fact that constrains every conclusion here. It
is enough to find large, consistent differences and not enough to rule small
ones out.

## Methods

![Flowchart of the analysis: samples from 3 WT and 3 STAT4 KO mice are merged into one Seurat object, passed through quality control with PercentageFeatureSet, normalised and reduced with SCTransform, RunPCA and RunUMAP, integrated with RunHarmony on genotype, clustered with FindNeighbors and FindClusters, then taken into differential expression by both the classical single-cell approach and pseudobulk, gene ontology, and differential abundance analysis](docs/images/analysis_workflow.png)

*My analysis workflow, as presented at the defence.*

The six mice are merged into a single Seurat object, filtered on
mitochondrial content and gene count, normalised with SCTransform, and
integrated with Harmony on genotype before clustering. Downstream, each
cluster goes into differential expression by two routes — the classical
single-cell test and per-mouse pseudobulk — feeding gene ontology enrichment
and the differential abundance analysis.

That method is unchanged in the rebuild. What changed is the code underneath
it: see [what I changed since the defence](#what-i-changed-since-the-defence).

## What I found

*The two figures below are from my thesis defence, June 2024. They predate the
corrections described in [NOTES.md](NOTES.md).*

I resolved 17 immune populations, including six neutrophil states that I named
after their top markers.

![UMAP of all immune cells coloured by the 17 annotated clusters, including six neutrophil states, B cells, NK cells, ILC1, T cell subsets, monocytes, pDC, mast cells and eosinophils](docs/images/umap_clusters.png)

The neutrophil compartment is where the genotypes differ most. In the
`Cstb_neu` state, glycogen metabolism genes are higher in the knockout, while
genes supporting leukocyte migration are lower:

![Violin plots of four genes in the Cstb_neu neutrophil state, knockout versus wild-type: Pgm1 and Gys1 are higher in the knockout, Csf3r and Pik3cd are lower](docs/images/neutrophil_genes.png)

**Pgm1** (phosphoglucomutase 1) and **Gys1** (glycogen synthase 1) are both
essentially off in wild-type neutrophils and clearly expressed in the knockout
— a shift toward glycogen metabolism of the kind described in
tumour-reprogrammed neutrophils. **Csf3r** (the G-CSF receptor) and **Pik3cd**
move the other way, alongside *Selplg* and *Il1b*, which is what pointed me to
leukocyte migration pathways in the enrichment analysis.

**What I would treat as provisional.** The specific gene counts, the GO
enrichment and the differential abundance result all depend on code paths I
have since corrected — in particular, my "downregulated" filter used a
`< 0.25` cutoff where it should have been `< -0.25`, and my cluster proportion
table contained structural zeros that biased the abundance test toward finding
nothing. The qualitative direction above rests on the genes confirmed by both
the single-cell and pseudobulk tests, which is the most robust part of the
original analysis, but I would not quote the numbers until I have rerun them.

## How the code is organised

![Five ordered steps: QC and clustering, annotation, abundance, differential expression, and enrichment; parameters live in config.yml, shared functions in R/, and 80 assertions in tests/](docs/images/pipeline.png)

The same method as above, rebuilt as five ordered scripts. Each reads the
previous step's object and writes its own outputs, so any step can be re-run
alone.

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
independent observations, so treating tens of thousands of cells as that many
data points gives p-values describing sequencing depth rather than biology. My
original ANOVA did exactly this and returned p-values down to 1e-304. Cluster
proportions, module scores and the pseudobulk arm of the DE now aggregate to
one value per mouse before testing. It costs an enormous amount of apparent
significance, and that significance was never real.

**A gene counts as changed only if two tests agree.** The single-cell Wilcoxon
test is sensitive but anti-conservative for the reason above; DESeq2 on
per-mouse pseudobulk respects the design but has little power with 3 vs 3. I
report a gene only if it passes both, with |log2FC| > 0.25 and BH-adjusted
p < 0.05 in each. The resulting lists are short, which is the honest outcome of
this design rather than a problem with it.

**Direction is fixed everywhere.** Every comparison is KO vs WT, so a positive
log2 fold change always means higher in the knockout. My original code compared
in different directions in different places, which made "upregulated" mean
opposite things in different parts of the same figure.

## Running it

Requires R ≥ 4.1. Package versions used for a run are written to
`results/session_info.txt`.

```r
# Packages
install.packages(c("BiocManager", "Seurat", "harmony", "dplyr", "ggplot2",
                   "patchwork", "yaml"))
BiocManager::install(c("DESeq2", "glmGamPoi", "clusterProfiler", "enrichplot",
                       "org.Mm.eg.db", "SingleR", "celldex", "multtest", "metap"))
```

```bash
# Tests — no data required, about a minute
Rscript tests/run_tests.R

# Full pipeline, from the project root
bash scripts/run_all.sh
```

The tests cover the functions that decide what counts as a changed gene, how
cluster proportions are built, and how clusters are named — the three places my
original analysis went wrong. `tests/test_pipeline_smoke.R` runs the whole DE
path on a small simulated dataset with two genes planted at a known direction,
and checks that they come back called correctly while the other 798 do not.

## Data

The input object (`data/raw/Scium-CD45-v1_Seurat.rds`) is **not** in this
repository. It belongs to Professor Sciumè's
laboratory, and is not mine to redistribute. `scripts/01_qc_cluster.R` stops
with an explanatory error when the file is absent.

## Limitations

**Three mice per group.** Every statistical statement here is limited by this.
A cluster proportion that does not differ significantly between genotypes has
not been shown to be equal; it has been shown that 3 vs 3 cannot resolve it.

**Clusters are defined once, across both genotypes.** Cells are clustered
together and then split by genotype, so a cell state existing only in the
knockout would be absorbed into an existing cluster rather than appearing as a
new one.

**Annotation is manual.** I assigned labels from conserved markers, with
SingleR as a cross-check rather than as the source. The six neutrophil states
are named after their top marker (Ifit3, Ngp, Ltf, Spp1, Ccl4, Cstb), which
describes what they express; it is not an established nomenclature.

**Harmony is run on genotype.** This corrects for the variable of interest,
which is deliberate — the comparison is within cell type, not between
embeddings — but it means the UMAP cannot be read as evidence about
genotype-driven structure.

**No wet-lab validation.** Nothing here has been confirmed at the protein level
or functionally.

**Mouse model.** AOM/DSS colitis-associated cancer is not sporadic human
colorectal cancer.



## Credits

The experimental work — mouse model, sorting, library preparation — was carried
out by the Immunology and Immunopathology Laboratory, Department of Molecular
Medicine, Sapienza University of Rome. This repository covers the computational
analysis, which was mine.

With thanks to Professor Giuseppe Sciumè and Dr Mattia Laffranchi for
supervision.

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
is not included here, or to the figures, which show unpublished results from
Professor Sciumè's laboratory.
