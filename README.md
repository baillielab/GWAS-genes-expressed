# Human-written sumary of GWAS-genes-expressed

In which [tissue-perturbation-cell type contexts] are [GWAS genes] over-represented? The answer ranks contexts within each disease group, and decides which tissue-perturbations are tested next in real experiments.

Principles:
- **A disease group is scored as a set.** Its causal genes are unknown and only weakly tagged by GWAS hits, so it is enough that some of its members stand out in a context.
- **A zero is not evidence.** Zeros come from sequencing depth, which varies widely between samples and runs. An undetected gene is left out, never counted as low.
- **A gene is compared with itself:** it is informative where it is expressed above its own level across contexts.
- **A group is compared with GWAS genes of similar expression level, in the same column.** Not with all genes: GWAS genes are expressed more widely and more highly than genes in general.
- **Donors are replicates.**
- **Delivered contexts are subtracted:** a gene that a delivered tissue-perturbation context already covers is removed from its group.

AI-written README below this point. 
===================================

# Requirements

Python ≥ 3.11 with numpy, pandas and scipy; matplotlib draws the plots, which are skipped without it. The script reads and writes local files only, writes only to out_dir, and writes nothing per donor unless `--per-column` asks for it. This repository is an export: the development tools (synthetic data, validation, the method comparison, building the synonym table) are kept outside it.

# Usage

```
python3 quantify-enrichment.py [DIR] [--genesets PATH] [--background PATH] [--synonyms PATH] [--out DIR] [--min-genes N] [--top N] [--forest] [--delivery PATH] [--per-column]
```

- **Expression files:** `DIR` and its subfolders, linked ones included, are searched for `Tissue[_Perturbation[_Donor]]_celltype_mean.tsv` (or `.tsv.gz`), with genes as rows and cell types as columns. Hidden files are skipped.
  - A gene is detected where its value is above 0. A gene absent from a file is 0 there. Empty cells, `NA`, `NaN` and the like are missing.
  - In a file name, write `_` as `%5F` and `/` as `%2F` (`LPS 5 µg%2FmL`). A file without a perturbation gets `baseline`. A file named otherwise is read with its whole name as the tissue, with a warning.
  - Gene and cell-type names are read as written (`NA` is a name, `01` is not `1`).
- **Donors:** columns with the same tissue, perturbation and cell type are donors. They may be columns named `<cell type>|<donor>`, repeated column names, or one file or subfolder per donor; a file per donor must name its perturbation.
- **Disease groups** (`--genesets`): a CSV with columns `gene_id` and `disease_group`. A `gene_id` may hold several comma-separated names; a `P<n>@` prefix is removed.
- **Background** (`--background`): a CSV with column `gene_id`, read like the disease groups: GWAS genes for any disease group at a permissive threshold (Data sources).
- **Delivery contexts** (`--delivery`): a CSV with columns `tissue` and `perturbation`, as decoded from the file names. Without it, nothing counts as covered, with a warning.

Settings are at the top of `quantify-enrichment.py`, with the command-line option in brackets. Default paths are relative to the script's folder; paths on the command line, to the current folder.
- input_dir = data/mmc (`DIR`); genesets = genesets/genesets.csv (`--genesets`); background = genesets/background.csv (`--background`); synonyms = data/gene_synonyms.tsv.gz (`--synonyms`); delivery = data/mmc/deliverylist.csv (`--delivery`)
- out_dir = results (`--out`): each run replaces `out_dir/<name of DIR>/`
- min_genes = 5 (`--min-genes`): fewest members **detected in a column** for a group to be scored there (Step 6)
- top_diseases = 100 (`--top`): disease groups in the summary heatmap
- forest_plots = False (`--forest`): one forest plot per disease group (slow)
- average_donors = True (`--per-column` sets it False), ci_level = 0.95: Step 7
- n_bins = 10: Step 4
- statistic = rank_surprisal: Step 5
- top_fraction = 0.10, significant_z = 3, covered_fraction = 0.5: Step 8

# Method

`c` is one column: one cell type of one donor. A context is a tissue-perturbation-cell type; a tissue-perturbation is one experiment. `g` is a gene, `G` a disease group, `x(g,c)` the expression of `g` in `c`; `g` is detected in `c` if x(g,c) > 0.

### Step 1: Scale

x′(g,c) = 10⁶ · x(g,c) / Σ x(·,c), summed over every gene of the file. A missing value stays missing. **Zeros-as-null:** from Step 2 on, a zero is treated as missing, so an undetected gene is left out of the level, the bins, the ranking and every count.

### Step 2: Specificity

level(g) is the mean of x′ over contexts, each context first averaged over its donors so that more donors do not weigh more. spec(g,c) = x′(g,c) / level(g). A gene with level 0 is left out. Dividing by the gene's own level removes what is constant about it, such as length, capture efficiency or being a housekeeping gene (as in EWCE, and Bryois et al. 2020).

### Step 3: Names

A name that matches a gene exactly, ignoring case, is kept. Otherwise it is looked up in the synonym table at its strongest tier only, and kept if that tier points to one gene in the data. Ensembl and UCSC version suffixes are ignored. The background is every matched background gene and every matched disease-group member; genes outside it are not used.

### Step 4: Expression-level bins

Background genes are split into n_bins equal bins by level(g). A group's genes are compared only with background genes in the same bin, so a group expressed more highly than the background cannot score from that alone (cf. the matched control genes of scDRS, Zhang et al. 2022).

### Step 5: Per-gene score

p(g,c) is the gene's percentile of spec among its bin's detected genes in `c`, in (0, 1], with ties sharing the average rank. The score is the **rank surprisal**, s(g,c) = −log(1 − p′), where p′ = p − 1/(2n) is the Hazen plotting position and n the bin's detected genes in `c`: the top gene scores log 2n, not infinity. It slopes through the whole bin and weights the top tail most. Only the score's shape matters, since z is unchanged by its offset and scale. The other shapes in the code (`rank`, `hinge`, `hinge_convex`, `trunc_surprisal`) exist only for the method comparison.

The **top-fraction call**, used only in Step 8: `g` is at the top in `c` if it is detected and its spec(g,c) is in the top top_fraction of its bin's genes in `c`.

### Step 6: Over-representation

n(G,c) is the number of members of G detected in `c`. **G is scored in `c` only if n(G,c) ≥ min_genes.** Because undetected members are left out, one group can be scored in some columns and not in others: a small group drops out of sparse columns. k(G,c) is the sum of the detected members' scores.

In each bin `b`, let n_b be the members detected in `c`, N_b the background genes detected in `c`, and μ_b, μ2_b the mean and mean square of those background genes' scores. Drawing n_b of the N_b genes at random without replacement gives:

- expected(G,c) = Σ_b n_b · μ_b
- V(G,c) = Σ_b n_b · (μ2_b − μ_b²) · (N_b − n_b) / (N_b − 1)
- z(G,c) = (k − expected) / √V
- fold(G,c) = k / expected

The test is the same in every column and for every group. A background gene scores about 1 on average (the mean of −log(1 − U) for uniform U), so `fold` is the group's total score over its bin-matched expectation: about 1 under the null and unbounded above. It is not a fold-change in hit counts.

### Step 7: Donors

For each context and group, k, expected, fold and z are averaged over the **scored** donor columns (Step 6). A context with none is left unscored. The interval of z is mean ± t · sd / √(donors), with t the Student's t quantile for ci_level; it shows how consistent the context is across donors. With `--per-column`, tables have one row per donor column, with no interval and no plots; Step 8 still uses the averages.

### Step 8: Coverage and next experiments

1. A group is **enriched** in a context where its z ≥ significant_z.
2. A member of G is **covered** when it is at the top (Step 5) in at least covered_fraction of the detected donor columns of a delivered context in which G is enriched.
3. Covered (group, gene) pairs are removed from that group only, and Steps 6–7 are repeated with the same scores. What remains is the signal the delivered contexts do not explain. Removing members can leave a group with fewer than min_genes detected members in some columns, so it loses those contexts (Step 6).
4. The tissue-perturbations not delivered are ranked greedily: first the one whose enriched contexts (rules 1 and 2) cover the most pairs not yet covered, then the one that adds the most beyond those, and so on until none adds any.

A random set of background genes has z ≈ 0 on average, but significant_z is not the same false-positive rate at every group size: the rank-surprisal null is right-skewed for small sets. On CELLxGENE Census (100 random background sets × 400 sample columns per size), P(z ≥ 3) per column is 0.0073 at 10 genes (skew +0.82) and 0.0029 at 300 (+0.17), against the normal 0.00135. The threshold giving the normal rate is 3.47 at 30 genes and 3.32 at 53. The uniform rank gives 0.0007–0.0014 at every size.

# Outputs

In `out_dir/<name of DIR>/`, replaced once every input has been read. A run stops if that folder would be in, or contain, `DIR`. Plot labels are coloured by tissue.
- **`all_enrichment.tsv`**: one row per disease group × context, sorted by group, then by z. Columns:
  - `tissue`, `perturbation`, `cell_type`, `disease_group`; `column` with `--per-column` (`<file>:<position>:<header>`)
  - `k`, `expected`, `fold`, `z`, `z_ci_lo`, `z_ci_hi`
  - `n_donors`: donor columns scored
  - `n_genes`: names in the group; `n_matched`: genes they matched
  - `n_valid`: members detected, n(G,c), the fewest over the donor columns

  Unscored rows are kept with empty measures: no donor column had min_genes members detected.
- **`summary_heatmap.png`**: z for the top_diseases groups with the highest value × every context. Blank cells are unscored.
- **`forest/<disease group>.png`** (with `--forest`): z and its interval for every scored context, highest first.
- **`covered_genes.tsv`**: one row per (group, gene) covered in Step 8, with `n_contexts` and `contexts`, the delivered contexts that cover it (`tissue|perturbation|cell_type`).
- **`*_delivery_subtracted`**: the table and heatmap after Step 8, written only if any pair is covered.
- **`next_experiments.tsv`**: the tissue-perturbations not delivered, in Step 8.4 order: `rank`, `tissue`, `perturbation`, `n_new_pairs`, `n_new_genes`, `n_disease_groups`, and `disease_groups` with the pairs each adds.
- **`gene_levels.tsv`**: level(g) and bin (1 to n_bins) of every background gene.
- **`ambiguous_genes.tsv`**: names with more than one possible gene, if any.

# Code

`quantify-enrichment.py`, one function per step:
- reading: `find_files`, `read_expression`, `parse_source`, `load_genesets`, `load_background`, `load_delivery`
- Step 1 `scaled`; Step 2 `gene_levels`; Step 3 `match_names`, `resolve`; Step 4 `expression_bins`
- Step 5 `per_gene_statistic` (the score) and `find_hits` (the top-fraction call)
- Step 6 `score`, Step 7 `summarise`, both through `enrichment`; Step 8 `enriched_pairs`, `covered_table`, `next_experiments`
- `analyse` reads the files and runs Steps 1–8; `analyse_matrix` runs Steps 2 and 4–8 on a matrix in memory. Both return the tables, `score` and `cover`, for reuse by the development tools. `main` reads the command line and writes the outputs.
- plots: `plot_heatmap`, `plot_forests`

# Data sources

`data/gene_synonyms.tsv.gz` maps each gene's known names and ids to a gene key (an Ensembl gene id, else an HGNC id): 773,649 rows, 81,502 keys, 2,772 names mapping to more than one gene. It was built from:
- **HGNC complete set:** https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt, downloaded 2026-08-01, sha256 `d03e548d9c144983e12b92fa003cba26329b7768271548290db025487ffef5f5`. The URL serves the current release, so a rebuild gives a slightly newer table.
- **GENCODE human release 49** (GRCh38, Ensembl 115): https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz, sha256 `d6e6fe0515c95b2a8cd36a853c1989cee9115c736c60237c56ae92b9daaaf7c4`

The gene sets rank FANTOM5 TSS by GWAS evidence (TSSw): credible sets with −log10 p > 6 and OR > 1.05, and their variants within 100 kb, weighted by proximity, fine-mapping PIP and the credible set's rank within its disease.
- **`genesets/genesets.csv`**: the top 20% of that ranking, each TSS with the disease groups whose variants reach it. The current file is run `002_fantom5_peak_TSSw-surprisal_d100000_p10`.
- **`genesets/background.csv`** (`fantom5tss`, `gene_id`): the top 50%, whatever the group. Why 50%: 95% of FANTOM5 TSS lie within 100 kb of some credible-set variant, so every linked TSS would be almost every gene. At 50% the background holds every disease-group gene, and blood pressure, the largest group, is 26% of it (61% at 20%).


# Limitations

- **Small groups:** z is a normal approximation with a right-skewed null for small groups (Step 8). Below about 50 members, read k and expected as well as z.
- **Unscored contexts:** a group with few members, or few left after Step 8, is unscored in columns where fewer than min_genes of them are detected, and sparse contexts lose small groups first.
- **Loci:** genes at one locus count separately, so neighbouring genes tagged by one GWAS signal inflate z. The TSS coordinates in `genesets.csv` would allow one count per locus.
- **Large groups:** a group that is a large part of the background is partly compared with itself: blood pressure is 26% of background genes.







