#!/usr/bin/env python3
"""GWAS disease-group over-representation in every tissue-perturbation-cell type context. See README.md.

Self-contained, for a trusted research environment: Python >= 3.11 with numpy, pandas and scipy, and
matplotlib for the plots, which are skipped without it. It reads and writes local files only. This copy is
an export: change it at its source, not here.
"""

# ==================================================================== settings
# Paths here are relative to this script's folder; paths given on the command line, to the current folder.
INPUT_DIR = "data/mmc"                  # expression files, searched recursively (DIR)
GENESETS = "genesets/genesets.csv"      # disease groups: columns gene_id, disease_group (--genesets)
BACKGROUND = "genesets/background.csv"  # GWAS background: column gene_id (--background)
SYNONYMS = "data/gene_synonyms.tsv.gz"  # gene names and ids -> gene key (--synonyms)
OUT_DIR = "results"                     # each run replaces OUT_DIR/<name of DIR>/ (--out)
DELIVERY = "data/mmc/deliverylist.csv"  # delivered contexts: columns tissue, perturbation (--delivery)
MIN_GENES = 5                           # fewest members in the background to score a group (--min-genes)
TOP_DISEASES = 100                      # disease groups in the summary heatmap (--top)
FOREST_PLOTS = False                    # one forest plot per disease group, slow (--forest)
AVERAGE_DONORS = True                   # Step 7: average over donors; False: one row per column (--per-column)
CI_LEVEL = 0.95                         # interval over donors
N_BINS = 10                             # Step 4: expression-level bins of the background
STATISTIC = "rank_surprisal"            # Step 5 per-gene weight: -log(1 - within-bin rank) (rank_scores)
TOP_FRACTION = 0.10                     # Step 8 coverage call, and the hinge/trunc knee: top fraction of its bin
SIGNIFICANT_Z = 3.0                     # Step 8: a group is enriched in a context from this z
COVERED_FRACTION = 0.5                  # Step 8: covered where it reaches the top fraction in this share of its detected donors

FILE_GLOB = "*celltype_mean.tsv"        # also .tsv.gz; Tissue[_Perturbation[_Donor]]_celltype_mean.tsv
FILENAME_RE = r"^(?P<tissue>[^_]+)_(?:(?P<perturbation>[^_]+)_)?(?:[^_]+_)?celltype_mean"
DEFAULT_PERTURBATION = "baseline"       # when the file name has none
DONOR_SEP = "|"                         # column "<cell type>|<donor>"
TIERS = ["ensembl_gene", "ensembl_transcript", "symbol", "prev", "alias", "ena", "ucsc"]  # strongest first

HEATMAP_COLORS = ["#257de0", "#efefef", "#ec4647"]  # below 0, 0, above 0
TISSUE_COLORS = ["#c55005", "#05846a", "#6a4ce2", "#018817", "#b94f7d", "#1874d6", "#da3338", "#9d6a03"]
OTHER_TISSUE_COLOR = "#666666"          # tissues beyond TISSUE_COLORS (tissues in name order)
HEATMAP_DPI, FOREST_DPI = 150, 100
# =============================================================================

import argparse
import glob
import re
import shutil
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd
from scipy.stats import t as t_dist

ROOT = Path(__file__).resolve().parent
CONTEXT = ["tissue", "perturbation", "cell_type"]
COLUMN = "column"                       # the level naming one column: "<file>:<position>:<header>"
COLUMNS = [*CONTEXT, COLUMN, "disease_group", "k", "expected", "fold", "z", "z_ci_lo", "z_ci_hi",
           "n_donors", "n_genes", "n_matched", "n_valid"]
VERSIONED_ID = re.compile(r"^(ENS[GT]\d+|UC\d+\w*)\.\d+$")
NA_VALUES = ["", "NA", "NaN", "nan", "N/A", "n/a", "NULL", "null", "None", "#N/A", "<NA>"]  # missing values


# ============================================================ reading the inputs

def find_files(indir):
    """Expression files in `indir` and its subfolders, following linked folders, skipping hidden files."""
    found = [p for pat in (FILE_GLOB, FILE_GLOB + ".gz")
             for p in glob.glob("**/" + pat, root_dir=indir, recursive=True)]
    return sorted(indir / p for p in found if (indir / p).is_file())


def parse_source(path):
    """(tissue, perturbation) from the file name, with %-escapes decoded (%2F is /)."""
    m = re.match(FILENAME_RE, path.name)
    if not m:
        print(f"warning: {path} is not named Tissue[_Perturbation[_Donor]]_celltype_mean.tsv; "
              "its whole name is taken as the tissue", file=sys.stderr)
        return unquote(path.name.split(".")[0]), DEFAULT_PERTURBATION
    return unquote(m["tissue"]), unquote(m["perturbation"] or DEFAULT_PERTURBATION)


def gene_names(path):
    """The gene names of one expression file, as read_expression reads them."""
    return pd.read_csv(path, sep="\t", usecols=[0], dtype=str, keep_default_na=False).iloc[:, 0]


def read_header(path):
    """The column headers of one expression file, as written."""
    return pd.read_csv(path, sep="\t", header=None, nrows=1, dtype=str, keep_default_na=False).iloc[0, 1:]


def read_expression(path):
    """Genes x columns, each column named by its cell type (header before DONOR_SEP). Names are kept as
    written ("NA" is a name, "01" is not 1), and repeated column names are kept, to be combined as donors."""
    header = read_header(path)
    e = pd.read_csv(path, sep="\t", header=None, skiprows=1, index_col=0, dtype={0: str},
                    keep_default_na=False, na_values=dict.fromkeys(range(1, len(header) + 1), NA_VALUES))
    if not all(map(pd.api.types.is_numeric_dtype, e.dtypes)):
        sys.exit(f"{path}: expression values must be numbers")
    e.columns = header.str.partition(DONOR_SEP)[0].to_numpy()
    return e[~e.index.duplicated()]


def split_names(values):
    """Upper-case gene names from gene_id cells: 'A,P1@B' gives A and B."""
    s = pd.Series(list(values), dtype=str).str.split(",").explode().str.strip().str.upper()
    return set(s.str.replace(r"^P\d+@", "", regex=True)) - {""}


def load_genesets(path):
    """{disease_group: {NAME}}. A group with no gene_id stays, empty."""
    g = pd.read_csv(path, usecols=["gene_id", "disease_group"], dtype=str, keep_default_na=False)
    g = g[g.disease_group != ""]
    return {name: split_names(grp.gene_id) for name, grp in g.groupby("disease_group")}


def load_background(path):
    """{NAME} of the GWAS background."""
    return split_names(pd.read_csv(path, usecols=["gene_id"], dtype=str, keep_default_na=False).gene_id)


def load_delivery(path):
    """{(tissue, perturbation)} delivered; empty, with a warning, if there is no delivery list."""
    if not Path(path).is_file():
        print(f"warning: no delivery list at {path}: nothing counts as covered (Step 8)", file=sys.stderr)
        return set()
    d = pd.read_csv(path, usecols=["tissue", "perturbation"], dtype=str, keep_default_na=False)
    return set(zip(d.tissue, d.perturbation, strict=True))


# ============================================================ Step 3: names

def unversioned(name):
    return VERSIONED_ID.sub(r"\1", name.upper())


def load_synonyms(path, names):
    """{tier: {NAME: {gene_key}}}, for the given upper-case names only."""
    s = pd.read_csv(path, sep="\t", usecols=["name", "gene_key", "tier"], dtype=str, keep_default_na=False)
    up = s.name.str.upper()
    keep = up.isin(names)
    syn = {}
    for tier, name, key in zip(s.tier[keep].tolist(), up[keep].tolist(), s.gene_key[keep].tolist(), strict=True):
        syn.setdefault(tier, {}).setdefault(name, set()).add(key)
    return syn


def resolve(tokens, genes, syn):
    """({TOKEN: gene}, ambiguity rows). An exact (case-insensitive) match is always kept. Otherwise a token
    is looked up at its strongest synonym tier only: kept if that points to one gene in the data."""
    direct = {g.upper(): g for g in genes}
    by_key, amb = {}, []
    for g in genes:
        look = unversioned(g)
        for t in TIERS:
            keys = syn.get(t, {}).get(look)
            if keys:
                if len(keys) > 1:
                    amb.append((g, "expression_name_multi_gene", t, g, ";".join(sorted(keys))))
                for k in keys:
                    by_key.setdefault(k, set()).add(g)
                break
    out = {}
    for tok in tokens:
        if tok in direct:
            g = out[tok] = direct[tok]
            other = {x for t in ("prev", "alias") for k in syn.get(t, {}).get(tok, ())
                     for x in by_key.get(k, ())} - {g}
            if other:
                amb.append((tok, "symbol_also_synonym_of", "direct", g, ";".join(sorted(other))))
            continue
        look = unversioned(tok)
        for t in TIERS:
            keys = syn.get(t, {}).get(look)
            if keys:
                hits = {x for k in keys for x in by_key.get(k, ())}
                if len(hits) == 1:
                    out[tok] = hits.pop()
                elif hits:
                    amb.append((tok, "multiple_targets_dropped", t, "", ";".join(sorted(hits))))
                break
    return out, amb


def match_names(sets, background_names, genes, synonyms):
    """({group: [gene]}, {background gene}, ambiguity rows). The background holds every member."""
    tokens = set().union(*sets.values(), background_names)
    names = tokens | {unversioned(n) for n in tokens.union(genes)}  # every name that resolve looks up
    mapping, amb = resolve(tokens, genes, load_synonyms(synonyms, names))
    members = {name: sorted({mapping[t] for t in toks if t in mapping}) for name, toks in sets.items()}
    background = {mapping[t] for t in background_names if t in mapping}.union(*members.values())
    return members, background, amb


def ambiguity_table(amb, sets, background_names):
    """Ambiguous names used by a disease group or the background, most widely used first."""
    uses = Counter(t for toks in sets.values() for t in toks)
    df = pd.DataFrame(amb, columns=["name", "kind", "tier", "resolved_to", "candidates"]).drop_duplicates()
    up = df.name.astype(str).str.upper()
    df["n_disease_groups"] = up.map(uses).fillna(0).astype(int)
    df["in_background"] = up.isin(background_names)
    df = df[(df.n_disease_groups > 0) | df.in_background]
    return df.sort_values(["n_disease_groups", "name"], ascending=[False, True])


# ============================================================ Steps 1-2: scale and specificity

def scaled(files, src, genes):
    """Step 1: `genes` x every column, in parts per million of the column's total over all its genes. A gene
    absent from a file is 0 there; a missing value stays NaN. Columns: (tissue, perturbation, cell_type, column)."""
    blocks = []
    for f in files:
        e = read_expression(f)
        total = e.sum(axis=0).to_numpy(np.float64)
        x = e.reindex(genes, fill_value=0).to_numpy(np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(total > 0, x * (1e6 / total), np.where(np.isnan(x), np.nan, 0.0))
        ids = [f"{f.name}:{i}:{h}" for i, h in enumerate(read_header(f))]
        cols = pd.MultiIndex.from_tuples([(*src[f], c, i) for c, i in zip(e.columns, ids, strict=True)],
                                         names=[*CONTEXT, COLUMN])
        blocks.append(pd.DataFrame(x.astype(np.float32), index=genes, columns=cols))
    return pd.concat(blocks, axis=1)


def gene_levels(x):
    """Step 2: level(g), the mean over contexts of each context's mean over its donor columns."""
    return x.T.groupby(level=CONTEXT, sort=False).mean().mean(axis=0).astype(np.float64)


# ============================================================ Steps 4-5: bins and hits

def expression_bins(level, n_bins):
    """Step 4: bin 0 .. n_bins - 1 of each gene, equal-sized by level (ties in order)."""
    r = level.rank(method="first").to_numpy() - 1
    return (r * min(n_bins, len(level)) // len(level)).astype(int)


def within_bin_pct(x, level, bins):
    """Each gene's specificity percentile in (0, 1] within its expression bin, per column, and `valid`
    (the value is present). Specificity is x / level; ties share the average percentile. This is the
    continuous quantity the rank statistic keeps and the coverage call thresholds -- its within-bin ranking
    is what gives invariance to the platform and the quantification. Undetected genes are already NaN here
    (zeros-as-null, applied in analyse_matrix), so they get no percentile and drop out of the ranking and the
    null; that is what makes the statistic invariant to the context's detection depth (see README, the leak)."""
    valid = ~np.isnan(x)
    spec = x / level[:, None]
    pct = np.zeros(x.shape, np.float64)
    for b in np.unique(bins):
        rows = bins == b
        pct[rows] = pd.DataFrame(spec[rows]).rank(pct=True).to_numpy()
    return pct, valid


def find_hits(x, level, bins, top_fraction):
    """The binary top-fraction call for Step 8 coverage ONLY, never the scoring statistic: (hit, valid),
    genes x columns. A gene's call is True where it is detected and in the top `top_fraction` of its bin's
    genes in the column by specificity x / level; valid: the value is present. Coverage needs a yes/no, so it
    is defined here independently of the graded per-gene weight that builds the z (see enriched_pairs)."""
    pct, valid = within_bin_pct(x, level, bins)
    return (pct > 1 - top_fraction) & (x > 0), valid


def rank_scores(x, level, bins, weight, top_fraction, weight_table=None):
    """Step 5, the per-gene scoring weight: (s, valid), genes x columns. Score each gene by a shape of its
    within-bin specificity percentile p, so the ranking's platform-invariance is kept while the information a
    single threshold would discard is not. The z built from `s` is affine-invariant in `s`, so only the
    *shape* matters, not its offset or scale. `weight`:
      "rank"            p itself -- the uniform within-bin rank.
      "rank_surprisal"  -log(1 - p): tail-weighted but still sloping through the bulk, and unbounded at top;
                        the method default (STATISTIC).
      "trunc_surprisal" max(0, log(top_fraction / (1 - p))): Zaykin's truncated product -- zero below the
                        top_fraction knee (flat bulk), the surprisal's information content above, unbounded.
      "hinge"           clip((p - (1 - top_fraction)) / top_fraction, 0, 1): flat below the knee (at
                        1 - top_fraction), graded and bounded in [0, 1] above it -- the top-fraction call made
                        continuous within the top. The knee moves with top_fraction (0.5 -> knee at 0.5).
      "hinge_convex"    the hinge squared: a gentle curve from the knee, steepening to 1 at the top.
      "table"           a tabulated weight w(p) given by `weight_table` = (p_knots, w_knots), linearly
                        interpolated -- a data-fitted shape (e.g. the log-likelihood ratio log f1(p)/f0(p),
                        the Neyman-Pearson weight). top_fraction is unused for this mode.
    trunc_surprisal vs rank_surprisal isolates bulk flatness; hinge vs trunc_surprisal isolates bounded vs
    unbounded top. An undetected gene has no percentile here (zeros-as-null): it scores 0 and, being invalid,
    enters no count in Step 6 (it never joins a bin's background mean)."""
    pct, valid = within_bin_pct(x, level, bins)
    if weight == "rank":
        s = pct
    elif weight in ("rank_surprisal", "trunc_surprisal"):
        # Surprisal of the SAME within-bin rank p that `rank` uses (pct), read through the Hazen plotting
        # position p - 0.5/n: this keeps the top gene finite (p = 1 would give infinite surprisal). n is the
        # detected count per column in the bin, from pct's own non-missing pattern -- not a second ranking
        # (DRY with within_bin_pct), and not nanmax of the average rank, which a top tie deflates below n.
        surp = np.full(x.shape, np.nan, np.float64)
        for b in np.unique(bins):
            rows = bins == b
            cnt = np.sum(~np.isnan(pct[rows]), axis=0)
            with np.errstate(divide="ignore", invalid="ignore"):
                surp[rows] = -np.log1p(-(pct[rows] - 0.5 / cnt))
        s = surp if weight == "rank_surprisal" else np.clip(surp + np.log(top_fraction), 0.0, None)
    elif weight == "hinge":
        s = np.clip((pct - (1 - top_fraction)) / top_fraction, 0.0, 1.0)
    elif weight == "hinge_convex":
        s = np.clip((pct - (1 - top_fraction)) / top_fraction, 0.0, 1.0) ** 2   # gentle near the knee, steep at top
    elif weight == "table":
        if weight_table is None:
            raise ValueError("weight='table' needs weight_table=(p_knots, w_knots)")
        s = np.interp(pct, weight_table[0], weight_table[1])                     # data-fitted w(p), e.g. log f1/f0
    else:
        raise ValueError(f"unknown rank weight {weight!r}")
    return np.where(x > 0, s, 0.0), valid


def per_gene_statistic(x, level, bins, statistic, top_fraction, weight_table=None):
    """Step 5, the per-gene scoring weight: (stat, valid), genes x columns. Every statistic is a continuous
    shape of the within-bin percentile (rank_scores); the method default is STATISTIC, "rank_surprisal",
    -log(1 - p). One switch, so every caller picks the statistic the same way. `weight_table` (a data-fitted weight
    for statistic="table") exists for the method comparison, which reads only the
    z. Step 8 coverage uses its own binary call (find_hits),
    never this weight."""
    return rank_scores(x, level, bins, statistic, top_fraction, weight_table)


# ============================================================ Steps 6-7: over-representation and donors

def score(stat, valid, bins, member_rows, min_genes):
    """Step 6 for every gene set x column: {k, expected, fold, z, n_valid}, each sets x columns.
    `stat`: the per-gene statistic, genes x columns -- a 0/1 hit or a continuous rank score. The null is
    the bin-matched background's mean and variance of `stat`, finite-population corrected; for a 0/1 hit
    this reduces exactly to the hit-rate p and p(1 - p). `member_rows`: one array of gene rows per set
    (negative entries ignored)."""
    m = np.zeros((len(member_rows), len(bins)), np.float32)
    for i, rows in enumerate(member_rows):
        rows = np.asarray(rows)
        m[i, rows[rows >= 0]] = 1
    s, v = stat.astype(np.float32), valid.astype(np.float32)
    k, n = (m @ s).astype(np.float64), (m @ v).astype(np.float64)
    expected, var = np.zeros_like(k), np.zeros_like(k)
    for b in np.unique(bins):
        rows = bins == b
        n_b = (m[:, rows] @ v[rows]).astype(np.float64)  # members with a value, per column
        big_n = v[rows].sum(axis=0, dtype=np.float64)    # background genes with a value
        s_b = s[rows].astype(np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            mu = np.where(big_n > 0, s_b.sum(axis=0) / big_n, 0.0)              # background mean of the statistic
            mu2 = np.where(big_n > 0, (s_b * s_b).sum(axis=0) / big_n, 0.0)     # ... and its second moment
            fpc = np.where(big_n > 1, (big_n - n_b) / (big_n - 1), 0.0)
        expected += n_b * mu
        var += n_b * (mu2 - mu * mu) * fpc
    ok = (n >= min_genes) & (var > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(ok, (k - expected) / np.sqrt(var), np.nan)
        fold = np.where(ok & (expected > 0), k / expected, np.nan)
    return {"k": np.where(ok, k, np.nan), "expected": np.where(ok, expected, np.nan), "fold": fold, "z": z,
            "n_valid": n}


def summarise(s, names, columns, n_names, n_matched, average=True):
    """Step 7: one row per context x disease group, every measure averaged over the context's donor columns;
    with average False, one row per column x disease group instead, with no interval."""
    keys = CONTEXT if average else [*CONTEXT, COLUMN]
    long = pd.DataFrame({c: np.tile(columns.get_level_values(c).to_numpy(), len(names)) for c in keys})
    long["disease_group"] = np.repeat(names, len(columns))
    for measure in ("k", "expected", "fold", "z", "n_valid"):
        long[measure] = s[measure].ravel()
    out = long.groupby([*keys, "disease_group"], sort=False).agg(
        k=("k", "mean"), expected=("expected", "mean"), fold=("fold", "mean"), z=("z", "mean"),
        sd=("z", "std"), n_donors=("z", "count"), n_valid=("n_valid", "min")).reset_index()
    with np.errstate(divide="ignore", invalid="ignore"):
        half = t_dist.ppf(0.5 + CI_LEVEL / 2, out.n_donors - 1) * out.pop("sd") / np.sqrt(out.n_donors)
    out["z_ci_lo"], out["z_ci_hi"] = out.z - half, out.z + half
    out["n_genes"] = out.disease_group.map(n_names)
    out["n_matched"] = out.disease_group.map(n_matched)
    out["n_valid"] = out.n_valid.astype(int)
    out = out[[c for c in COLUMNS if c in out]].sort_values(["disease_group", "z"], ascending=[True, False], na_position="last")
    return out.reset_index(drop=True)


def enrichment(hit, valid, bins, genes, columns, members, n_names, n_matched, min_genes, average=True):
    """Steps 6-7 for every disease group: one row per context (or column) x disease group."""
    names = list(members)
    s = score(hit, valid, bins, [genes.get_indexer(members[n]) for n in names], min_genes)
    return summarise(s, names, columns, n_names, n_matched, average)


# ============================================================ Step 8: coverage and next experiments

def enriched_pairs(res, hit, valid, genes, columns, members):
    """Step 8.1-2 in every context: (tissue, perturbation, cell_type, disease_group, gene) for each member
    that is a hit in at least COVERED_FRACTION of the donor columns of a context where its group is enriched."""
    ctx = list(columns.droplevel(COLUMN))
    pos = {c: i for i, c in enumerate(dict.fromkeys(ctx))}
    onehot = np.zeros((len(ctx), len(pos)), np.float32)
    onehot[np.arange(len(ctx)), [pos[c] for c in ctx]] = 1
    n_hit, n_valid = hit.astype(np.float32) @ onehot, valid.astype(np.float32) @ onehot
    well = (n_hit >= COVERED_FRACTION * n_valid) & (n_valid > 0)
    rows_of = {}
    for name, g in members.items():
        r = genes.get_indexer(g)
        rows_of[name] = r[r >= 0]
    enriched = res[res.z >= SIGNIFICANT_Z]
    rows = []
    for t, p, c, name in zip(enriched.tissue, enriched.perturbation, enriched.cell_type, enriched.disease_group,
                            strict=True):
        r = rows_of[name]
        rows += [(t, p, c, name, genes[g]) for g in r[well[r, pos[(t, p, c)]]]]
    return pd.DataFrame(rows, columns=[*CONTEXT, "disease_group", "gene"])


def covered_table(covered):
    """Step 8.2: one row per covered (disease group, gene), with the delivered contexts that cover it."""
    if covered.empty:
        return pd.DataFrame(columns=["disease_group", "gene", "n_contexts", "contexts"])
    c = covered.assign(context=covered.tissue + "|" + covered.perturbation + "|" + covered.cell_type)
    out = c.groupby(["disease_group", "gene"]).context.agg(n_contexts="size", contexts="; ".join).reset_index()
    return out.sort_values(["disease_group", "n_contexts", "gene"], ascending=[True, False, True])


def next_experiments(pairs, delivered):
    """Step 8.4: the tissue-perturbations not delivered, greedily by the (group, gene) pairs each newly covers."""
    tp = list(zip(pairs.tissue, pairs.perturbation, strict=True))
    done = {(g, x) for t, g, x in zip(tp, pairs.disease_group, pairs.gene, strict=True) if t in delivered}
    cand = {}
    for t, g, x in zip(tp, pairs.disease_group, pairs.gene, strict=True):
        if t not in delivered:
            cand.setdefault(t, set()).add((g, x))
    rows = []
    while cand:
        t = max(sorted(cand), key=lambda u: len(cand[u] - done))  # a tie goes to the first by name
        new = cand.pop(t) - done
        if not new:
            break
        done |= new
        groups = Counter(g for g, _ in new)
        rows.append((len(rows) + 1, *t, len(new), len({x for _, x in new}), len(groups),
                     "; ".join(f"{g} ({n})" for g, n in sorted(groups.items(), key=lambda i: (-i[1], i[0])))))
    return pd.DataFrame(rows, columns=["rank", "tissue", "perturbation", "n_new_pairs", "n_new_genes",
                                       "n_disease_groups", "disease_groups"])


# ============================================================ the analysis

def analyse(files, src, sets, background_names, synonyms, delivered, min_genes=MIN_GENES, n_bins=N_BINS,
            top_fraction=TOP_FRACTION, average=AVERAGE_DONORS, statistic=STATISTIC):
    """Steps 1-8 on the expression `files` ({file: (tissue, perturbation)} in `src`). Returns a dict:
    results and subtracted (per context, or per column if not `average`; subtracted is None if nothing is
    covered), contexts (results averaged over donors, whatever `average`), covered, next, levels, ambiguity,
    and the internals score, cover, valid, bins, genes, columns, members."""
    every_gene = pd.Index(sorted(set().union(*(set(gene_names(f)) for f in files))))
    members, background, amb = match_names(sets, background_names, every_gene, synonyms)  # Step 3
    x = scaled(files, src, pd.Index(sorted(background)))                                  # Step 1
    n_names = {k: len(v) for k, v in sets.items()}
    r = analyse_matrix(x, members, n_names, delivered, min_genes, n_bins, top_fraction, average, statistic)
    r["ambiguity"] = ambiguity_table(amb, sets, background_names)
    return r


def analyse_matrix(x, members, n_names, delivered, min_genes=MIN_GENES, n_bins=N_BINS, top_fraction=TOP_FRACTION,
                   average=AVERAGE_DONORS, statistic=STATISTIC, weight_table=None):
    """Steps 2 and 4-8 on `x`: background genes x columns, on a scale where 0 is not detected and NaN is
    missing, with columns (tissue, perturbation, cell_type, column). `members`: {group: [gene in x]}. The
    same dict as `analyse`, without ambiguity. Zeros-as-null is the rule: an undetected gene (0) becomes NaN
    here, so it is left out of `level`, the bins, the ranking and every count. The z uses the graded per-gene
    weight `statistic` (default STATISTIC, the rank surprisal); Step 8 coverage uses its own binary call."""
    x = x.where(x > 0)                                                                    # zeros-as-null rule
    level = gene_levels(x)                                                                # Step 2
    genes = level.index[level > 0]
    x, level = x.loc[genes], level.loc[genes]
    bins = expression_bins(level, n_bins)                                                 # Step 4
    arr, lev = x.to_numpy(), level.to_numpy(np.float32)
    score, valid = per_gene_statistic(arr, lev, bins, statistic, top_fraction, weight_table)  # Step 5: z weight
    cover, _ = find_hits(arr, lev, bins, top_fraction)                                    # Step 8: coverage call
    columns = x.columns
    del x
    n_matched = {k: len(v) for k, v in members.items()}
    args = (score, valid, bins, genes, columns)
    res = enrichment(*args, members, n_names, n_matched, min_genes)                       # Steps 6-7
    pairs = enriched_pairs(res, cover, valid, genes, columns, members)                    # Step 8
    covered = pairs[np.array([t in delivered for t in zip(pairs.tissue, pairs.perturbation, strict=True)], bool)]
    subtracted = None
    if len(covered):
        drop = set(zip(covered.disease_group, covered.gene, strict=True))
        kept = {k: [g for g in v if (k, g) not in drop] for k, v in members.items()}
        subtracted = enrichment(*args, kept, n_names, n_matched, min_genes, average)
    per = res if average else enrichment(*args, members, n_names, n_matched, min_genes, average)
    return {"results": per, "subtracted": subtracted, "contexts": res, "covered": covered_table(covered),
            "next": next_experiments(pairs, delivered),
            "levels": pd.DataFrame({"gene": genes, "level": level.to_numpy(), "bin": bins + 1}),
            "score": score, "cover": cover, "valid": valid, "bins": bins, "genes": genes,
            "columns": columns, "members": members}


# ============================================================ plots (skipped without matplotlib)

def tissue_colors(tissues):
    return {t: TISSUE_COLORS[i] if i < len(TISSUE_COLORS) else OTHER_TISSUE_COLOR
            for i, t in enumerate(sorted(set(tissues)))}


def plot_heatmap(res, path, top, colors, note=""):
    """z: the `top` disease groups with the highest value x every context, coloured from the lowest to the
    highest value, neutral at 0."""
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    from matplotlib.figure import Figure

    strongest = res.groupby("disease_group")["z"].max().dropna().nlargest(top).index
    if strongest.empty:
        print(f"no disease group to show: {path.name} not drawn", file=sys.stderr)
        return
    m = res[res.disease_group.isin(strongest)]
    m = m.pivot(index="disease_group", columns=CONTEXT, values="z").loc[strongest].sort_index(axis=1)
    v = m.to_numpy(float)
    scale = TwoSlopeNorm(0, min(np.nanmin(v), -1e-9), max(np.nanmax(v), 1e-9))
    cmap = LinearSegmentedColormap.from_list("diverging", HEATMAP_COLORS)
    cmap.set_bad("#ffffff")
    fig = Figure(figsize=(0.22 * v.shape[1] + 5, 0.22 * v.shape[0] + 3))
    ax = fig.add_subplot()
    im = ax.imshow(v, cmap=cmap, norm=scale, aspect="auto")
    ax.set_xticks(range(v.shape[1]), ["-".join(c) for c in m.columns], rotation=90, fontsize=7)
    for label, c in zip(ax.get_xticklabels(), m.columns, strict=True):
        label.set_color(colors[c[0]])
    ax.set_yticks(range(v.shape[0]), m.index, fontsize=7)
    ax.set_xticks(np.arange(v.shape[1] + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(v.shape[0] + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="#ffffff", lw=1.5)
    for i in np.flatnonzero([a[:2] != b[:2] for a, b in zip(m.columns[:-1], m.columns[1:], strict=True)]):
        ax.axvline(i + 0.5, color="#666666", lw=0.8)  # tissue-perturbation boundary
    ax.tick_params(which="both", length=0)
    ax.spines[:].set_visible(False)
    ax.set_title(f"z{note} (mean over donors): the {len(strongest)} disease groups with the highest value",
                 loc="left", fontsize=10)
    fig.colorbar(im, ax=ax, label="z", shrink=0.4)
    fig.savefig(path, dpi=HEATMAP_DPI, bbox_inches="tight")


def plot_forests(res, outdir, colors, note=""):
    """Per disease group: z and its interval for every context, highest first."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    outdir.mkdir()
    fig, used = Figure(), set()
    FigureCanvasAgg(fig)  # one figure and canvas for every plot, so that text layouts are reused: faster
    for name, d in res.dropna(subset=["z"]).groupby("disease_group"):
        d = d.sort_values("z")
        c = d.tissue.map(colors).tolist()
        y = np.arange(len(d))
        height = 0.2 * len(d) + 1.2
        fig.clear()
        fig.set_size_inches(8, height)
        ax = fig.add_subplot()
        fig.subplots_adjust(left=2.4 / 8, right=0.97, bottom=0.6 / height, top=1 - 0.45 / height)
        ax.axvline(0, color="#9c9c9c", lw=1)
        ax.hlines(y, d.z_ci_lo, d.z_ci_hi, colors=c, lw=2)
        ax.scatter(d.z, y, c=c, s=25, edgecolors="white", linewidths=1, zorder=3)
        ax.set_yticks(y, ["-".join(x) for x in d[CONTEXT].itertuples(index=False)], fontsize=7)
        for label, color in zip(ax.get_yticklabels(), c, strict=True):
            label.set_color(color)
        ax.set_ylim(-0.7, len(d) - 0.3)
        ax.set_xlabel(f"z (mean over donors, {CI_LEVEL:.0%} interval)")
        ax.set_title(f"{name}{note}  (n_valid {d.n_valid.min()}-{d.n_valid.max()})", loc="left", fontsize=10, y=1.0)
        ax.grid(axis="x", color="#eeeeee", lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        stem = re.sub(r"[^\w.-]+", "_", name).strip("_")
        while stem.lower() in used:  # names that differ only in replaced characters or case
            stem += "_"
        used.add(stem.lower())
        fig.savefig(outdir / f"{stem}.png", dpi=FOREST_DPI)


def can_plot():
    try:
        import matplotlib  # noqa: F401
        return True
    except ImportError:
        print("matplotlib is not installed: plots are skipped", file=sys.stderr)
        return False


# ============================================================ command line

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("indir", nargs="?", type=Path, default=ROOT / INPUT_DIR)
    ap.add_argument("--genesets", type=Path, default=ROOT / GENESETS)
    ap.add_argument("--background", type=Path, default=ROOT / BACKGROUND)
    ap.add_argument("--synonyms", type=Path, default=ROOT / SYNONYMS)
    ap.add_argument("--out", type=Path, default=ROOT / OUT_DIR)
    ap.add_argument("--min-genes", type=int, default=MIN_GENES)
    ap.add_argument("--top", type=int, default=TOP_DISEASES)
    ap.add_argument("--forest", action="store_true", default=FOREST_PLOTS)
    ap.add_argument("--delivery", type=Path, default=ROOT / DELIVERY)
    ap.add_argument("--per-column", dest="average", action="store_false", default=AVERAGE_DONORS,
                    help="Step 7: one row per donor column, not averaged over donors")
    a = ap.parse_args()
    files = find_files(a.indir)
    if not files:
        sys.exit(f"no files matching {FILE_GLOB!r} in {a.indir}")
    run = a.out / a.indir.resolve().name
    indir, out = a.indir.resolve(), run.resolve()
    if out == indir or out in indir.parents or indir in out.parents:
        sys.exit(f"the results folder {run} would overlap the input folder {a.indir}: choose another --out")

    # Read every input before the previous results are replaced.
    sets, background_names = load_genesets(a.genesets), load_background(a.background)
    delivered = load_delivery(a.delivery)
    src = {f: parse_source(f) for f in files}
    if missing := delivered - set(src.values()):
        print(f"warning: {len(missing)} of {len(delivered)} delivery tissue-perturbations are not in the "
              "input: " + "; ".join("-".join(x) for x in sorted(missing)), file=sys.stderr)
    r = analyse(files, src, sets, background_names, a.synonyms, delivered, a.min_genes, average=a.average)

    shutil.rmtree(run, ignore_errors=True)
    run.mkdir(parents=True)
    if len(r["ambiguity"]):
        r["ambiguity"].to_csv(run / "ambiguous_genes.tsv", sep="\t", index=False)
        print(f"{len(r['ambiguity'])} ambiguous gene names -> {run / 'ambiguous_genes.tsv'}", file=sys.stderr)
    r["levels"].to_csv(run / "gene_levels.tsv", sep="\t", index=False, float_format="%.6g")
    r["covered"].to_csv(run / "covered_genes.tsv", sep="\t", index=False)
    r["next"].to_csv(run / "next_experiments.tsv", sep="\t", index=False)
    tables = [(r["results"], "", "")]
    if r["subtracted"] is not None:
        tables.append((r["subtracted"], "_delivery_subtracted", ", delivery-subtracted"))
    plots = a.average and can_plot()  # plots are per context: none with --per-column
    colors = tissue_colors(r["results"].tissue)
    for res, tag, note in tables:
        res.to_csv(run / f"all_enrichment{tag}.tsv", sep="\t", index=False, float_format="%.6g")
        if plots:
            plot_heatmap(res, run / f"summary_heatmap{tag}.png", a.top, colors, note)
            if a.forest:
                plot_forests(res, run / f"forest{tag}", colors, note)
    print(f"{len(files)} files, {len(r['columns'])} columns, {r['results'].groupby(CONTEXT).ngroups} contexts, "
          f"{len(r['genes']):,} background genes, {len(r['covered']):,} (group, gene) pairs covered by "
          f"delivery contexts -> {run}/")


if __name__ == "__main__":
    main()
