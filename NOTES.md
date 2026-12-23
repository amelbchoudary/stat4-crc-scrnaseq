# What changed from the original analysis

My 2024 analysis lived in five long scripts (`project_singlecell.R`, `DET.R`,
`GO_after_DE.R`, `ANOVA.R`, `anovaR.Rmd`) written as a working scratchpad: run
interactively, out of order, with blocks copied per cell type. That is a normal
way to do exploratory analysis and a bad way to leave it.

This file lists every substantive bug I found when rewriting it, what it does,
and where it is fixed. Ten are listed; five of them reach figures in my thesis
presentation.

Each is covered by a regression test, so it cannot quietly return.

---

## 1. "Downregulated" included upregulated genes

**Was** (`DET.R`, repeated for every cell type):

```r
downregulated_X <- merge_dat_X$gene[which(merge_dat_X$avg_log2FC.sc < 0.25 &
                                          merge_dat_X$avg_log2FC.bulk < 0.25 & ...)]
```

The threshold is `< 0.25`, not `< -0.25`. Every gene with a fold change below
+0.25 qualifies — including genes that went *up* slightly, and genes that
barely moved. The downregulated lists are therefore not lists of downregulated
genes.

**Now** `classify_de()` in `R/de.R` requires `avg_log2FC < -threshold` in both
tests. **Test:** "a weak positive fold change is not 'down'".

**Reaches:** the presentation's DEG count figure, whose "down" column is
labelled `avg_log2FC < 0.25`. Those counts need recomputing, and the GO
enrichment of the DOWN sets is built on the same lists.

---

## 2. Significance was taken from raw p-values

**Was** `p_val.bulk < 0.05 & p_val.sc < 0.05` — the unadjusted columns, across
roughly 15,000 genes tested per cluster.

**Now** `classify_de()` uses `p_val_adj_sc` and `p_val_adj_bulk`.
**Test:** "raw significance without adjusted significance is not called".

**Reaches:** every gene list, so every downstream GO result.

---

## 3. Cluster proportions contained false zeros

**Was** (`project_singlecell.R`): the proportion table was built from a
three-way contingency table,

```r
contingency_table <- table(Idents(sct), sct$Sample_Tag, sct$Genotype)
```

which creates a cell for every cluster × mouse × genotype combination —
including every mouse paired with the genotype it does not belong to. Those
combinations are necessarily zero. The per-cluster t-tests then read six
values per genotype, three real and three structural zeros:

```r
WT_data <- cluster_data[cluster_data$Var3 == "WT", "Freq"]   # 6 values, 3 of them 0
```

This pulls both group means toward zero and inflates the within-group
variance, so the test is biased toward finding nothing.

**Now** `cluster_proportions()` in `R/abundance.R` builds one row per mouse ×
cluster, attaches each mouse's own genotype, and errors if any mouse maps to
more than one. **Tests:** "each mouse appears under one genotype only",
"three mice per genotype per cluster", "a real absence is the only zero".

**Reaches:** the "Non significant Differential Abundance Patterns" slide. In
that figure every cluster's boxes extend down to zero, which is the signature
of this bug. **The differential abundance conclusion needs rerunning before it
can be relied on** — the direction of the bias means a real difference could
have been hidden.

---

## 4. QC filtering was discarded

**Was:**

```r
rds_subset <- subset(final_seurat, subset = percent.mt <= 8 & ...)   # filtered
sct <- rds_subset
sct <- SCTransform(rds_obj, vars.to.regress = "percent.mt")          # unfiltered!
```

`sct` is assigned the filtered object and then immediately overwritten by
SCTransform applied to `rds_obj` — the original object, before tag selection
and before QC. Everything downstream runs on unfiltered cells.

**Now** `scripts/01_qc_cluster.R` carries one object through, and reports cell
counts before and after filtering.

---

## 5. Module-score ANOVA treated cells as replicates

**Was** (`ANOVA.R`): `aov(T11 ~ cluster, data = data_anova)` over ~8,000 cells,
giving F-values in the hundreds and p-values down to 1e-304. With six mice, a
p-value of 1e-304 is a statement about how many cells were sequenced.

**Now** `module_scores_by_mouse()` averages to one value per mouse × cluster
first, and `anova_module_by_cluster()` runs the ANOVA and Tukey post-hoc on
those. **Test:** "module scores are averaged per mouse".

**Reaches:** the neutrophil module-score slide. The ranking of the clusters may
well survive; the p-values will not, and should not be quoted.

---

## 6. Cluster labels were applied positionally

**Was** (`project_singlecell.R`):

```r
dittoDotPlot(sct, genes, group.by = "seurat_clusters") +
  scale_y_discrete(labels = newcluster.ids)
```

`scale_y_discrete(labels = ...)` assigns labels to axis breaks **in the order
ggplot happens to produce them**, which is not necessarily `0, 1, 2, ...`. The
same vector is also applied elsewhere via `plyr::mapvalues`, which *is* keyed
correctly — so the labels are right in some figures and not others.

In the presentation's marker dot plot the two do not line up: reading the
cluster rows against the marker columns, the row labelled with one cell type
carries another's markers (the B-cell markers `Ms4a1`/`Cd22`/`Ighd` do not sit
on the `B cells` row). The underlying analysis is unaffected — only that
figure's labels.

**Now** labels live in `config.yml` keyed by cluster id, and `label_clusters()`
looks them up by id and errors on an unknown one. Plots are built from the
`cluster` metadata column, never from axis-label vectors. **Tests:** "the
mapping is independent of input order", "cluster 10 is Cstb_neu, not the tenth
label", "a factor of ids maps by its labels, not its codes".

**Reaches:** the "Top Biomarkers" slide, which needs regenerating.

---

## 7. GO figures were titled with the wrong cluster

**Was** (`GO_after_DE.R`):

```r
x <- dotplot(GO_up_down_BPf_Ccl4, showCategory = 7) + ggtitle("Gene Ontology for Cstb_neu")
dotplot(GO_up_down_BPf_Ifit3, showCategory = 7) + ggtitle("Gene Ontology for ngp_neu ")
dotplot(GO_up_down_BPf_Spp1, showCategory = 5) + ggtitle("Gene Ontology for Ccl4_neu")
```

Three plots are titled with a different cluster than the data they show. The
titles were copy-pasted along with the blocks.

**Now** `go_dotplot(go_result, cluster)` takes the cluster name and builds the
title from it, so the title cannot disagree with the data.

**Reaches:** the GO slide, labelled "Cstb_neu". Check which cluster it actually
shows before reusing it.

---

## 8. Comparison direction was inconsistent

**Was:** most comparisons are `ident.1 = KO, ident.2 = WT`, but the monocyte
ones are reversed:

```r
mono.de <- FindMarkers(sct, ident.1 = "Clec4eMono_WT", ident.2 = "Clec4eMono_KO")
```

so "upregulated" means higher in KO for most clusters and higher in WT for
those. Nothing in the output records which.

**Now** direction is set once in `config.yml` (`ident_1: KO`, `ident_2: WT`)
and used by every comparison. Positive log2FC always means higher in KO.

---

## 9. Two cell types were built from the wrong results

**Was** (`DET.R`):

```r
merge_dat_CD4R <- merge(CD4R.de, bulk.CD4R.de, CD4Ry = "gene")
merge_dat_CD4R <- merge_dat[order(merge_dat$p_val.bulk), ]   # overwritten with merge_dat
...
downregulated_CD4 <- sort(downregulated_CD4R, decreasing = TRUE)  # CD4 gets CD4R's list
```

The "CD4 rest" merged table is overwritten by whatever `merge_dat` held at the
time, and the CD4+ T downregulated list is then assigned the "CD4 rest" one.
Two of the reported gene lists do not belong to the cell type they are
labelled with.

Related, and harmless only by luck: `merge(..., CD4Ry = "gene")` misspells
`by`, so the argument is ignored and `merge` falls back to joining on all
shared column names. It happens to give the right answer here because `gene`
is the only shared name. The same typo appears as `NKy`, `monoy`, `masty`,
`Ltf_neuy` and others.

**Now** `de_all_clusters()` loops over cluster names, so each result is built
and stored under its own name with no opportunity to cross-assign, and every
merge is explicit.

---

## 10. Pseudobulk identities did not match

**Was** (`DET.R`):

```r
bulk.ngp_neu.de <- FindMarkers(pseudo, ident.1 = "Ngp-neu_KO", ident.2 = "Ngp-neu_WT", ...)
```

Note `Ngp-neu` with a hyphen against `Ngp_neu` with an underscore everywhere
else. `AggregateExpression` rewrites punctuation in group labels — and, as
confirmed while writing this, **in the metadata values too**, not only in the
cell names. The original code worked around it by hand-typing the hyphenated
form, inconsistently: some calls use `Ngp-neu_KO`, others `Ngp_neu_KO`, and
several `VlnPlot` calls request idents that cannot exist, such as
`c("Ngp_neu_WT", "Ngp-neu_KO")` — one of each.

**Now** `make_pseudobulk()` maps the rewritten labels back to the originals
with `restore_labels()`, which matches ignoring punctuation and case and
errors rather than guessing if two labels become indistinguishable.
**Tests:** "the pseudobulk identity survives Seurat's renaming", "every real
cluster label survives a round trip".

---

## Also changed, not bugs

- **One DE function instead of seventeen copies.** `DET.R` repeats the same
  ~25-line block per cell type, which is how 1, 8 and 9 above spread.
- **Parameters are in `config.yml`.** Thresholds were previously written
  inline, sometimes with different values in different places.
- **Nothing writes to the home directory.** Paths like
  `/Users/amelchoudary/Desktop/Thesis /top100.csv` are replaced by paths
  relative to the project root.
- **`anovaR.Rmd` is dropped** — it duplicated `ANOVA.R`.
- **A fixed seed** (`config.yml`) for UMAP, clustering and bootstrapping.

## Not addressed

- **Clustering resolution (0.5) and PC count (20) are inherited**, not
  re-justified. The original tried several and kept these.
- **Neutrophil subclustering** was done separately in the thesis and is not yet
  part of this pipeline; the six states are treated as top-level clusters.
- **Module score gene lists** came from a spreadsheet
  (`module_data - Sheet1.csv`) that is not in this repository. `03_abundance.R`
  skips that section when the score columns are absent.

## What still needs doing

Several results in my thesis depend on the lists affected by 1, 2, 3 and 9.
Before any of this is published or reused, I need to rerun the pipeline on the
original object and regenerate the affected figures. The qualitative headline —
that STAT4 loss in innate lymphocytes changes neutrophil state — rests on the
genes confirmed by both the single-cell and pseudobulk tests, which is the most
robust part of the original analysis, but the specific gene counts and p-values
should not be quoted until they are recomputed.
