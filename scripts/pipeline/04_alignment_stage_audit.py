#!/usr/bin/env python3
"""
Audit of how much of the genome underlies a snippy -> Gubbins -> snp-sites ->
snp-dists distance matrix, and how far each step shrinks pairwise distances.

Pipeline audited
    snippy-core                      -> clean.full.aln            (all sites)
    run_gubbins.py clean.full.aln    -> gubbins.filtered_polymorphic_sites.fasta,
                                        gubbins.recombination_predictions.gff
    snp-sites -c <filtered fasta>    -> clean.core.aln            (SNP sites only,
                                        columns with ANY non-ACGT dropped)
    snp-dists clean.core.aln         -> final distance matrix

What it reports
    1. Site counts at each stage (full alignment, core, variable core,
       Gubbins-filtered, final) and the share of variable sites that fall in
       recombination blocks.
    2. The effective recombination-free core length: core positions (ACGT in all
       isolates) that are outside every Gubbins recombination block.
    3. Pairwise distances before Gubbins (variable core sites in clean.full.aln)
       versus the final matrix, for same-lineage pairs, and (optional) against
       Pathogenwatch distances.

Note: clean.core.aln is SNP-only, so its length is the number of SNP sites
retained, not a genome length. Run on it, a core-length calculation would
report 100% unambiguous sites by construction.

Usage
    python alignment_stage_audit.py \
        --full-aln clean.full.aln \
        --gff gubbins.recombination_predictions.gff \
        --filtered-fasta gubbins.filtered_polymorphic_sites.fasta \
        --core-aln clean.core.aln \
        --final-dists species.clean.core.dists.tsv \
        --meta TE_metadata.csv \
        --pw pathogenwatch_difference-matrix.csv \
        --outdir alignment_audit
"""
import importlib, subprocess, sys
def _ensure(pkgs):   # install missing Python packages automatically
    for mod, pip_name in pkgs.items():
        try:
            importlib.import_module(mod)
        except ImportError:
            print(f"Installing missing Python package: {pip_name}", file=sys.stderr)
            subprocess.check_call([sys.executable, "-m", "pip", "install", pip_name])
_ensure({'Bio': 'biopython', 'numpy': 'numpy', 'pandas': 'pandas', 'matplotlib': 'matplotlib'})

import argparse
import os

import numpy as np
import pandas as pd
from Bio import SeqIO

ACGT = np.array([65, 67, 71, 84], dtype=np.uint8)   # A C G T (upper case)


def read_alignment(path):
    ids, seqs = [], []
    for rec in SeqIO.parse(path, "fasta"):
        ids.append(rec.id)
        seqs.append(str(rec.seq).upper().encode("ascii"))
    length = len(seqs[0])
    assert all(len(s) == length for s in seqs), f"{path}: sequences differ in length"
    arr = np.empty((len(seqs), length), dtype=np.uint8)
    for i, s in enumerate(seqs):
        arr[i] = np.frombuffer(s, dtype=np.uint8)
    return ids, arr


def pairwise_diffs(X):
    """Pairwise number of differing columns (all columns assumed comparable)."""
    n = X.shape[0]
    D = np.zeros((n, n), dtype=np.int32)
    for i in range(n - 1):
        d = (X[i + 1:] != X[i]).sum(axis=1)
        D[i, i + 1:] = d
        D[i + 1:, i] = d
    return D


def read_matrix(path, sep=None):
    df = pd.read_csv(path, sep=sep, engine="python", index_col=0,
                     encoding="utf-8-sig")
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df


def merged_blocks(gff_path):
    """Union of recombination blocks as sorted, non-overlapping 1-based intervals."""
    iv = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            iv.append((int(f[3]), int(f[4])))
    if not iv:
        return np.empty(0, int), np.empty(0, int)
    iv.sort()
    merged = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    m = np.array(merged)
    return m[:, 0], m[:, 1]


def in_blocks(pos1, starts, ends):
    """pos1: 1-based positions. Returns boolean array: inside any merged block."""
    if len(starts) == 0:
        return np.zeros(len(pos1), dtype=bool)
    k = np.searchsorted(starts, pos1, side="right") - 1
    ok = k >= 0
    inside = np.zeros(len(pos1), dtype=bool)
    inside[ok] = pos1[ok] <= ends[k[ok]]
    return inside


def slope_origin(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return float((x * y).sum() / (x * x).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full-aln", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--filtered-fasta", required=True)
    ap.add_argument("--core-aln", required=True)
    ap.add_argument("--final-dists", required=True,
                    help="snp-dists output (tab-separated)")
    ap.add_argument("--meta", default=None,
                    help="TE_metadata.csv with columns id and ST (for same-lineage pairs)")
    ap.add_argument("--pw", default=None,
                    help="Pathogenwatch difference matrix CSV (optional)")
    ap.add_argument("--reference-id", default="Reference")
    ap.add_argument("--max-pw", type=int, default=100)
    ap.add_argument("--outdir", default="alignment_audit")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    # ---- full alignment: core and variable core sites -----------------------
    ids, arr = read_alignment(a.full_aln)
    n_all, L = arr.shape
    keep = [i for i, x in enumerate(ids) if x != a.reference_id]
    print(f"records in full alignment: {n_all}  (excluding '{a.reference_id}': {len(keep)})")
    print(f"alignment length (reference positions): {L:,}")

    acgt = np.isin(arr, ACGT)
    core_mask = acgt.all(axis=0)                       # ACGT in every record
    ref_row = arr[0]
    variable = core_mask & (arr != ref_row).any(axis=0)
    core_len = int(core_mask.sum())
    var_pos0 = np.flatnonzero(variable)
    print(f"core length (ACGT in all records): {core_len:,} ({core_len / L:.1%} of alignment)")
    print(f"variable core sites before Gubbins: {len(var_pos0):,}")

    # ---- recombination blocks -------------------------------------------------
    starts, ends = merged_blocks(a.gff)
    block_bp = int((ends - starts + 1).sum()) if len(starts) else 0
    print(f"recombination blocks (merged union): {len(starts):,} blocks, "
          f"{block_bp:,} positions = {block_bp / L:.1%} of alignment")
    var_in_block = in_blocks(var_pos0 + 1, starts, ends)
    print(f"variable core sites inside a recombination block: {var_in_block.sum():,} "
          f"({var_in_block.mean():.1%})")
    core_pos1 = np.flatnonzero(core_mask) + 1
    core_in_block = in_blocks(core_pos1, starts, ends)
    eff_len = int((~core_in_block).sum())
    print(f"effective recombination-free core length: {eff_len:,} "
          f"({eff_len / core_len:.1%} of core)")

    # ---- Gubbins filtered fasta and final SNP alignment -----------------------
    f_ids, f_arr = read_alignment(a.filtered_fasta)
    n_frac = float(np.isin(f_arr, np.array([ord("N"), ord("-"), ord("?")],
                                           dtype=np.uint8)).mean())
    print(f"Gubbins filtered polymorphic sites: {f_arr.shape[1]:,} columns; "
          f"{n_frac:.1%} of cells are N/gap (masked or missing)")
    c_ids, c_arr = read_alignment(a.core_aln)
    print(f"final SNP alignment (clean.core.aln): {c_arr.shape[1]:,} SNP sites "
          f"retained after snp-sites -c")
    print(f"  -> {c_arr.shape[1] / max(len(var_pos0), 1):.1%} of the pre-Gubbins "
          f"variable core sites survive to the matrix")

    # ---- distances: before Gubbins versus final ------------------------------
    names = [ids[i] for i in keep]
    X = arr[np.ix_(keep, np.flatnonzero(variable))]
    D_pre = pd.DataFrame(pairwise_diffs(X), index=names, columns=names)
    D_pre.to_csv(os.path.join(a.outdir, "pre_gubbins_core_snp_dists.csv"))

    D_fin = read_matrix(a.final_dists, sep="\t")
    common = [x for x in names if x in D_fin.index and x != a.reference_id]
    D_pre = D_pre.loc[common, common]
    D_fin = D_fin.loc[common, common]
    iu = np.triu_indices(len(common), 1)
    pre = D_pre.values[iu].astype(float)
    fin = D_fin.values[iu].astype(float)

    same = np.ones(len(pre), dtype=bool)
    st = None
    if a.meta:
        te = pd.read_csv(a.meta, encoding="utf-8-sig")
        te.columns = [c.lower() for c in te.columns]
        st = te.set_index("id")["st"].reindex(common).astype(str).to_numpy(dtype=object)
        same = (st[:, None] == st[None, :])[iu]

    ratio = fin[same & (pre > 0)] / pre[same & (pre > 0)]
    print(f"\nSame-lineage pairs: {int(same.sum()):,}")
    print(f"final / pre-Gubbins distance ratio: median {np.median(ratio):.2f} "
          f"(IQR {np.percentile(ratio, 25):.2f}-{np.percentile(ratio, 75):.2f})")

    # ---- optional: Pathogenwatch comparison -----------------------------------
    pw_pair = None
    if a.pw:
        PW = read_matrix(a.pw, sep=",")
        c2 = [x for x in common if x in PW.index]
        PWm = PW.loc[c2, c2]
        idx2 = [common.index(x) for x in c2]
        sub = np.ix_(idx2, idx2)
        iu2 = np.triu_indices(len(c2), 1)
        pw = PWm.values[iu2].astype(float)
        pre2 = D_pre.values[sub][iu2].astype(float)
        fin2 = D_fin.values[sub][iu2].astype(float)
        same2 = (np.ones(len(pw), dtype=bool) if st is None else
                 (st[idx2][:, None] == st[idx2][None, :])[iu2])
        w = same2 & (pw <= a.max_pw)
        s_pre = slope_origin(pw[w], pre2[w])
        s_fin = slope_origin(pw[w], fin2[w])
        print(f"\nSame-lineage pairs with PW <= {a.max_pw}: {int(w.sum()):,}")
        print(f"slope (alignment SNPs per PW SNV, through origin): "
              f"before Gubbins {s_pre:.2f}; final matrix {s_fin:.2f}")
        for lab, d in [("before Gubbins", pre2), ("final matrix", fin2)]:
            q = same2 & (pw <= 10)
            print(f"  {lab}: 95th percentile of distance among PW<=10 pairs = "
                  f"{np.percentile(d[q], 95):.1f}")
        pw_pair = (pw, pre2, fin2, w)

    # ---- plots -------------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ncol = 3 if pw_pair is not None else 2
    fig, ax = plt.subplots(1, ncol, figsize=(5 * ncol, 4.4))
    s = same & (pre <= 500)
    ax[0].scatter(pre[s], fin[s], s=8, alpha=0.4)
    lim = max(pre[s].max(), fin[s].max()) if s.any() else 1
    ax[0].plot([0, lim], [0, lim], "k--", lw=0.8)
    ax[0].set_xlabel("Distance before Gubbins (variable core sites)")
    ax[0].set_ylabel("Final matrix distance")
    ax[0].set_title("A. Effect of Gubbins + snp-sites -c\n(same-lineage pairs)")
    ax[1].hist(ratio, bins=40, color="#2B83BA")
    ax[1].axvline(np.median(ratio), color="firebrick")
    ax[1].set_xlabel("Final / pre-Gubbins distance")
    ax[1].set_ylabel("Pairs")
    ax[1].set_title("B. Shrinkage of within-lineage distances")
    if pw_pair is not None:
        pw, pre2, fin2, w = pw_pair
        ax[2].scatter(pw[w], pre2[w], s=8, alpha=0.4, label="before Gubbins")
        ax[2].scatter(pw[w], fin2[w], s=8, alpha=0.4, label="final matrix")
        xs = np.array([0, a.max_pw])
        ax[2].plot(xs, xs * s_pre, color="C0")
        ax[2].plot(xs, xs * s_fin, color="C1")
        ax[2].axvline(10, ls="--", color="k", lw=0.8)
        ax[2].set_xlabel("Pathogenwatch distance")
        ax[2].set_ylabel("Alignment SNP distance")
        ax[2].set_title("C. Which matrix tracks Pathogenwatch?")
        ax[2].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "FigS_alignment_audit.png"), dpi=300)
    fig.savefig(os.path.join(a.outdir, "FigS_alignment_audit.pdf"))
    print(f"\nWrote figures and the pre-Gubbins matrix to {a.outdir}/")


if __name__ == "__main__":
    main()