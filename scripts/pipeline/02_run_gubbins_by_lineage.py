#!/usr/bin/env python3
"""
Per-lineage Gubbins: audit existing results, run missing lineages, collect summaries.

It works with the layout you already have, one folder per lineage whose Gubbins
outputs are prefixed with the lineage name, for example

    bactinspector_analysis/ST101/ST101.final_tree.tre
                                 ST101.recombination_predictions.gff
                                 ST101.filtered_polymorphic_sites.fasta
                                 ST101.per_branch_statistics.csv
                                 ST101_clean_full_aln          (lineage alignment)

and also with folders whose outputs use the default "gubbins." prefix. The prefix
is detected from the GFF file name, so nothing needs to be renamed.

Stages (--stage)
  audit    check, for every lineage in the lineage table with >= --min-genomes
           genomes, which result files exist; compare tree tips with the lineage
           table; write audit_by_lineage.csv. Run this first.
  collect  summarise recombination per lineage -> lineage_rm.csv and copy trees to
           trees/<lineage>.nwk with tip labels renamed to table IDs (input for the
           Fig 5 R script).
  prepare  split a combined alignment into per-lineage alignments (for lineages
           that still need a run).
  run      run Gubbins on prepared alignments (needs run_gubbins.py on PATH).
  all      prepare + run + collect
  rerun-noref  rewrite each existing lineage alignment WITHOUT the reference sequence
           and run Gubbins again in <results-root>_noref (then use --stage collect on it).
           Add --mask-cps (with --cps-table) to also mask the capsule locus; output goes to
           <results-root>_noref_cpsmask (sensitivity analysis for r/m).

Typical use with your existing results
    python run_gubbins_by_lineage.py --lineage-table lineage_isolate_table.csv \
        --results-root bactinspector_analysis --stage audit
    python run_gubbins_by_lineage.py --lineage-table lineage_isolate_table.csv \
        --results-root bactinspector_analysis --stage collect \
        [--cps-start N --cps-end M]

r/m: by default r/m is estimated as (SNPs inside recombination blocks, from the
GFF attribute snp_count) / (columns in <prefix>.filtered_polymorphic_sites.fasta).
The audit prints the header of <prefix>.per_branch_statistics.csv so that you can
name the recombination-SNP and point-mutation-SNP columns yourself with
--rec-col and --mut-col; the script then uses sum(rec)/sum(mut) instead.
Check either estimate against the r/m that your Gubbins version reports.
"""
import importlib, subprocess, sys
def _ensure(pkgs):   # install missing Python packages automatically
    for mod, pip_name in pkgs.items():
        try:
            importlib.import_module(mod)
        except ImportError:
            print(f"Installing missing Python package: {pip_name}", file=sys.stderr)
            subprocess.check_call([sys.executable, "-m", "pip", "install", pip_name])
_ensure({'pandas': 'pandas', 'numpy': 'numpy', 'Bio': 'biopython'})

import argparse
import concurrent.futures as cf
import glob
import os
import re
import shlex
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

ACGT = (65, 67, 71, 84)
SUFFIXES = {
    "gff": ".recombination_predictions.gff",
    "tree": ".final_tree.tre",
    "filtered": ".filtered_polymorphic_sites.fasta",
    "per_branch": ".per_branch_statistics.csv",
    "node_tree": ".node_labelled.final_tree.tre",
}
NOT_ALIGNMENT = ("filtered_polymorphic_sites", "branch_base", "summary_of_snp",
                 "recombination_predictions", "final_tree", "per_branch", ".log", ".csv",
                 ".tre", ".vcf", ".embl", ".phylip", ".gff")
ALN_EXT = (".fasta", ".fa", ".aln", ".fas", ".fna", ".phy")


# ----------------------------------------------------------------------------
# FASTA / Newick helpers
# ----------------------------------------------------------------------------
def read_fasta_records(path):
    rid, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if rid is not None:
                    yield rid, "".join(parts).upper().encode("ascii")
                rid, parts = line[1:].split()[0], []
            elif line:
                parts.append(line.strip())
    if rid is not None:
        yield rid, "".join(parts).upper().encode("ascii")


def write_fasta_record(fh, rid, seq_bytes, width=80):
    fh.write(">" + rid + "\n")
    s = seq_bytes.decode("ascii")
    for i in range(0, len(s), width):
        fh.write(s[i:i + width] + "\n")


def fasta_headers(path):
    ids = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def fasta_columns(path):
    n, started = 0, False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if started:
                    break
                started = True
            elif started:
                n += len(line.strip())
    return n


def count_variable_sites(path):
    rows = [np.frombuffer(s, dtype=np.uint8) for _, s in read_fasta_records(path)]
    if len(rows) < 2:
        return 0
    arr = np.vstack(rows)
    states = np.zeros(arr.shape[1], dtype=np.int8)
    for b in ACGT:
        states += (arr == b).any(axis=0)
    return int((states >= 2).sum())


def mask_region(src, dst, start, end):
    with open(dst, "w") as out:
        for rid, seq in read_fasta_records(src):
            b = bytearray(seq)
            b[start - 1:end] = b"N" * (min(end, len(b)) - start + 1)
            write_fasta_record(out, rid, bytes(b))


# leaf labels: preceded by "(" or "," and followed by ":" "," or ")"; internal node
# labels follow ")" and are therefore not matched
LEAF_RE = re.compile(r"([(,]\s*)('?[^():,;\[\]']+'?)(?=\s*[:,)])")


def newick_tips(text):
    return [m.group(2).strip("'") for m in LEAF_RE.finditer(text)]


def rename_newick_tips(text, mapping):
    def sub(m):
        lab = m.group(2).strip("'")
        return m.group(1) + mapping.get(lab, m.group(2))
    return LEAF_RE.sub(sub, text)


# ----------------------------------------------------------------------------
# Discovery of existing outputs
# ----------------------------------------------------------------------------
def discover(root, lineage):
    """Find the Gubbins files of one lineage, whatever their prefix."""
    folder = os.path.join(root, lineage)
    info = dict(lineage=lineage, folder=folder, folder_exists=os.path.isdir(folder), prefix=None)
    for k in SUFFIXES:
        info[k] = None
    info["alignment"] = None
    if not info["folder_exists"]:
        return info
    files = sorted(os.listdir(folder))
    gffs = [f for f in files if f.endswith(SUFFIXES["gff"])]
    if gffs:
        pref = f"{lineage}{SUFFIXES['gff']}"
        chosen = pref if pref in gffs else gffs[0]
        info["prefix"] = chosen[: -len(SUFFIXES["gff"])]
    else:   # fall back to any other Gubbins output to get a prefix
        for k in ("tree", "filtered", "per_branch"):
            hits = [f for f in files if f.endswith(SUFFIXES[k])]
            if hits:
                info["prefix"] = hits[0][: -len(SUFFIXES[k])]
                break
    if info["prefix"] is not None:
        for k, suf in SUFFIXES.items():
            p = os.path.join(folder, info["prefix"] + suf)
            info[k] = p if os.path.exists(p) else None

    # lineage alignment: <lineage>_clean_full_aln*, then other alignment-like names
    def looks_like_alignment(name):
        low = name.lower()
        return not any(x in low for x in NOT_ALIGNMENT)
    cands = [f for f in files if f.startswith(f"{lineage}_clean_full_aln")]
    cands += [f for f in files if f.startswith(lineage) and f.lower().endswith(ALN_EXT) and f not in cands]
    cands += [f for f in files if "aln" in f.lower() and f not in cands]
    for f in cands:
        if not looks_like_alignment(f):
            continue
        p = os.path.join(folder, f)
        if os.path.isdir(p):
            inner = [x for x in sorted(os.listdir(p)) if x.lower().endswith(ALN_EXT)]
            if inner:
                info["alignment"] = os.path.join(p, inner[0])
                break
        elif os.path.isfile(p):
            info["alignment"] = p
            break
    return info


# ----------------------------------------------------------------------------
# Tip-label matching
# ----------------------------------------------------------------------------
def load_tip_map(path):
    if not path:
        return {}
    m = pd.read_csv(path, encoding="utf-8-sig")
    return dict(zip(m.iloc[:, 0].astype(str), m.iloc[:, 1].astype(str)))


def build_tip_to_id(tips, ids, strip_re, explicit, ref_id="Reference"):
    """Map tree tip labels to lineage-table IDs. Returns (mapping, unmatched list)."""
    idset = set(ids)
    mapping, unmatched = {}, []
    for t in tips:
        if t == ref_id:
            continue            # the reference sequence is an expected extra tip
        if t in explicit and explicit[t] in idset:
            mapping[t] = explicit[t]
        elif t in idset:
            mapping[t] = t
        else:
            s = re.sub(strip_re, "", t) if strip_re else t
            base = os.path.basename(s)
            hit = next((c for c in (s, base, s.replace("-", "_"), base.replace("-", "_")) if c in idset), None)
            if hit:
                mapping[t] = hit
            else:
                unmatched.append(t)
    return mapping, unmatched


# ----------------------------------------------------------------------------
# GFF and r/m
# ----------------------------------------------------------------------------
def parse_gff(path, cps_start=None, cps_end=None):
    n_blocks, snps, intervals, taxa_all, cps_taxa, cps_blocks = 0, 0, [], set(), set(), 0
    has_snp_count, attr_keys, blocks = False, set(), []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            s, e = int(f[3]), int(f[4])
            n_blocks += 1
            intervals.append((s, e))
            attr_keys.update(re.findall(r"(\w+)=", f[8]))
            m = re.search(r'snp_count="?(\d+)', f[8])
            if m:
                snps += int(m.group(1)); has_snp_count = True
            t = re.search(r'taxa="([^"]+)"', f[8])
            tx = t.group(1).split() if t else []
            taxa_all.update(tx)
            blocks.append((s, e, tx))
            if cps_start and cps_end and s <= cps_end and e >= cps_start:
                cps_blocks += 1
                cps_taxa.update(tx)
    union_bp = 0
    if intervals:
        intervals.sort()
        cs, ce = intervals[0]
        for s, e in intervals[1:]:
            if s <= ce + 1:
                ce = max(ce, e)
            else:
                union_bp += ce - cs + 1
                cs, ce = s, e
        union_bp += ce - cs + 1
    return dict(n_blocks=n_blocks, snps_in_blocks=snps if has_snp_count else np.nan,
                bp_in_blocks_union=union_bp, taxa_with_blocks=len(taxa_all),
                blocks_overlapping_cps=cps_blocks, cps_taxa=sorted(cps_taxa),
                attr_keys=sorted(attr_keys), blocks=blocks)


def cps_summary(blocks, cps_start, cps_end, ref_id, n_genomes, max_frac):
    """Blocks overlapping the capsule locus, split into sub-clade blocks (kept) and
    basal blocks (dropped). A block is basal if it includes the reference sequence
    or is shared by more than max_frac of the lineage's genomes: those usually
    reflect the reference differing from the whole lineage, not a capsule switch
    within the lineage."""
    kept, basal = [], []
    if not (cps_start and cps_end):
        return kept, basal
    for s, e, tx in blocks:
        if not (s <= cps_end and e >= cps_start):
            continue
        is_basal = (ref_id in tx) or (n_genomes and len([x for x in tx if x != ref_id]) > max_frac * n_genomes)
        (basal if is_basal else kept).append((s, e, tx))
    return kept, basal


def load_cps_table(path):
    """Per-lineage capsule-locus coordinates (each lineage was mapped to its own
    reference, so coordinates differ). Columns are found by name: a lineage column
    (or the first column), a start column and an end column."""
    df = pd.read_csv(path, encoding="utf-8-sig", sep=None, engine="python")
    cols = {c: c.lower() for c in df.columns}
    lin = next((c for c, l in cols.items() if "lineage" in l or l in ("st", "sequence_type")), df.columns[0])
    st = next((c for c, l in cols.items() if "start" in l), None)
    en = next((c for c, l in cols.items() if "end" in l or "stop" in l), None)
    if st is None or en is None:
        sys.exit(f"Could not find start/end columns in {path}; columns are {list(df.columns)}")
    return {str(r[lin]): (int(r[st]), int(r[en])) for _, r in df.iterrows()}


def read_per_branch(path):
    """Gubbins writes this '.csv' file tab-separated in some versions; sniff it."""
    with open(path) as fh:
        first = fh.readline()
    sep = "\t" if first.count("\t") >= first.count(",") and "\t" in first else ","
    df = pd.read_csv(path, sep=sep)
    df.columns = [c.strip() for c in df.columns]
    return df


def per_branch_metrics(path, ref_id, rec_col=None, mut_col=None):
    """r/m = sum(SNPs inside recombinations) / sum(SNPs outside recombinations).

    Also returns the value without the branch leading to the reference sequence
    and the share of all SNPs that sit on that branch (a diagnostic: a high share
    means the reference is far from the lineage and can bias r/m)."""
    df = read_per_branch(path)
    cols = list(df.columns)

    def find(pattern, override):
        if override:
            for c in cols:
                if c.lower() == override.strip().lower():
                    return c
        for c in cols:
            if re.search(pattern, c, re.I):
                return c
        return None
    rc, mc = find(r"inside.*recomb", rec_col), find(r"outside.*recomb", mut_col)
    tc = find(r"^total\s*snps", None)
    if rc is None or mc is None:
        return None, f"could not find SNP-inside/outside columns (have: {cols})"
    node = df[cols[0]].astype(str).str.strip()
    rec = pd.to_numeric(df[rc], errors="coerce").fillna(0)
    mut = pd.to_numeric(df[mc], errors="coerce").fillna(0)
    is_ref = node == ref_id
    out = dict(
        r_m_all_branches=rec.sum() / mut.sum() if mut.sum() > 0 else np.nan,
        r_m_excl_reference=(rec[~is_ref].sum() / mut[~is_ref].sum()) if mut[~is_ref].sum() > 0 else np.nan,
        snps_inside_recomb=int(rec.sum()), snps_outside_recomb=int(mut.sum()),
        reference_branch_found=bool(is_ref.any()))
    if tc is not None:
        tot = pd.to_numeric(df[tc], errors="coerce").fillna(0)
        out["reference_branch_snp_share"] = tot[is_ref].sum() / tot.sum() if tot.sum() > 0 else np.nan
    else:
        out["reference_branch_snp_share"] = np.nan
    return out, "ok"


# ----------------------------------------------------------------------------
# Lineage selection
# ----------------------------------------------------------------------------
def select_lineages(table, min_genomes, subset):
    counts = table.groupby("lineage").size()
    lineages = [l for l, n in counts.items() if n >= min_genomes]
    if subset:
        wanted = [x.strip() for x in subset.split(",") if x.strip()]
        lineages = [l for l in lineages if l in wanted]
    lineages.sort(key=lambda l: (-counts[l], l))
    return lineages, counts


# ----------------------------------------------------------------------------
# Stage: audit
# ----------------------------------------------------------------------------
def audit(args, table, lineages, counts):
    explicit = load_tip_map(args.tip_map)
    cps_map = load_cps_table(args.cps_table) if args.cps_table else {}
    rows, problems, printed_headers = [], [], False
    for l in lineages:
        d = discover(args.results_root, l)
        ids = list(table.loc[table.lineage == l, "isolate_id"])
        row = dict(lineage=l, genomes_in_table=len(ids), folder=d["folder_exists"], prefix=d["prefix"],
                   gff=bool(d["gff"]), tree=bool(d["tree"]), filtered_fasta=bool(d["filtered"]),
                   per_branch=bool(d["per_branch"]), alignment=bool(d["alignment"]))
        if not d["folder_exists"]:
            problems.append(f"{l}: no folder in {args.results_root} ({len(ids)} genomes in table)")
        else:
            missing = [k for k in ("gff", "tree", "filtered", "per_branch") if not d[k]]
            if missing:
                problems.append(f"{l}: missing {', '.join(missing)}")
        tips = []
        if d["tree"]:
            with open(d["tree"]) as fh:
                tips = newick_tips(fh.read())
            mapping, unmatched = build_tip_to_id(tips, ids, args.strip_regex, explicit, args.reference_id)
            row.update(tree_tips=len(tips), has_reference_tip=args.reference_id in tips,
                       tips_matched=len(mapping), tips_unmatched=len(unmatched),
                       table_ids_not_in_tree=len(set(ids) - set(mapping.values())))
            if unmatched:
                problems.append(f"{l}: {len(unmatched)} of {len(tips)} tree tips do not match table IDs, e.g. {unmatched[:3]}")
        if d["alignment"]:
            aln_ids = fasta_headers(d["alignment"])
            row.update(alignment_records=len(aln_ids), alignment_length=fasta_columns(d["alignment"]))
            if args.count_sites:
                row["variable_sites_alignment"] = count_variable_sites(d["alignment"])
        if d["filtered"]:
            row["filtered_sites"] = fasta_columns(d["filtered"])
        if d["gff"]:
            cs, ce = cps_for(args, l, cps_map)
            g = parse_gff(d["gff"], cs, ce)
            row.update(cps_coordinates_found=bool(cs and ce), gff_blocks=g["n_blocks"], gff_has_snp_count=not np.isnan(g["snps_in_blocks"]),
                       gff_has_taxa="taxa" in g["attr_keys"])
            if not printed_headers:
                print(f"GFF attributes found in {l}: {g['attr_keys']}")
        if d["per_branch"] and not printed_headers:
            with open(d["per_branch"]) as fh:
                print(f"{l} per_branch_statistics header: {fh.readline().strip()}")
            printed_headers = True
        rows.append(row)
    df = pd.DataFrame(rows)
    os.makedirs(args.outdir, exist_ok=True)
    df.to_csv(os.path.join(args.outdir, "audit_by_lineage.csv"), index=False)
    pd.set_option("display.width", 250)
    print("\n" + df.to_string(index=False))
    print("\nProblems found:" if problems else "\nNo problems found.")
    for p in problems:
        print("  -", p)
    return df


# ----------------------------------------------------------------------------
# Stage: collect
# ----------------------------------------------------------------------------
def cps_for(args, lineage, cps_map):
    if lineage in cps_map:
        return cps_map[lineage]
    return (args.cps_start, args.cps_end) if args.cps_start and args.cps_end else (None, None)


def collect(args, table, lineages):
    explicit = load_tip_map(args.tip_map)
    cps_map = load_cps_table(args.cps_table) if args.cps_table else {}
    block_rows = []
    os.makedirs(os.path.join(args.outdir, "trees"), exist_ok=True)
    rows, cps_rows = [], []
    for l in lineages:
        d = discover(args.results_root, l)
        if not d["gff"]:
            print(f"  {l}: no GFF found, skipped")
            continue
        ids = list(table.loc[table.lineage == l, "isolate_id"])
        cs, ce = cps_for(args, l, cps_map)
        g = parse_gff(d["gff"], cs, ce)
        mapping = {}
        kept, basal = cps_summary(g["blocks"], cs, ce, args.reference_id, len(ids), args.cps_max_taxa_frac)
        sites = fasta_columns(d["filtered"]) if d["filtered"] else None
        r_m_gff = (g["snps_in_blocks"] / sites) if (sites and not np.isnan(g["snps_in_blocks"])) else np.nan
        row = dict(lineage=l, prefix=d["prefix"], genomes_in_table=len(ids), r_m=r_m_gff,
                   r_m_method="GFF snp_count / filtered polymorphic sites (rough)",
                   r_m_gff=r_m_gff, n_blocks=g["n_blocks"], snps_in_blocks=g["snps_in_blocks"],
                   bp_in_blocks_union=g["bp_in_blocks_union"], filtered_polymorphic_sites=sites,
                   taxa_with_blocks=g["taxa_with_blocks"],
                   cps_start=cs, cps_end=ce,
                   blocks_overlapping_cps=g["blocks_overlapping_cps"],
                   cps_blocks_subclade=len(kept), cps_blocks_basal=len(basal))
        for kind, blist in (("subclade", kept), ("basal", basal)):
            for s_, e_, tx_ in blist:
                block_rows.append(dict(lineage=l, start=s_, end=e_, kind=kind, n_taxa=len(tx_),
                                       taxa=" ".join(tx_)))
        if d["per_branch"]:
            pb, msg = per_branch_metrics(d["per_branch"], args.reference_id, args.rec_col, args.mut_col)
            if pb is None:
                print(f"  {l}: {msg}")
            else:
                row.update(pb)
                use = pb["r_m_excl_reference"] if (args.exclude_reference_branch and pb["reference_branch_found"]) else pb["r_m_all_branches"]
                if not np.isnan(use):
                    row["r_m"] = use
                    row["r_m_method"] = ("per_branch_statistics: sum(inside) / sum(outside recombination), "
                                         + ("excluding the reference branch" if (args.exclude_reference_branch and pb["reference_branch_found"]) else "all branches"))
        if d["alignment"] and args.count_sites:
            row["variable_sites_alignment"] = count_variable_sites(d["alignment"])
        if d["tree"]:
            with open(d["tree"]) as fh:
                txt = fh.read()
            tips = newick_tips(txt)
            mapping, unmatched = build_tip_to_id(tips, ids, args.strip_regex, explicit, args.reference_id)
            row.update(tree_tips=len(tips), tips_unmatched=len(unmatched))
            renamed = rename_newick_tips(txt, {k: v for k, v in mapping.items() if k != v})
            with open(os.path.join(args.outdir, "trees", f"{l}.nwk"), "w") as out:
                out.write(renamed)
            if unmatched:
                print(f"  {l}: {len(unmatched)} tips could not be matched to table IDs (kept as is): {unmatched[:3]}")
        kept_taxa = sorted({x for _, _, tx_ in kept for x in tx_ if x != args.reference_id})
        for taxon in kept_taxa:
            cps_rows.append(dict(lineage=l, taxon=mapping.get(taxon, taxon)))
        rows.append(row)
    if not rows:
        print("No lineage results found to summarise.")
        return
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.outdir, "lineage_rm.csv"), index=False)
    pd.DataFrame(cps_rows, columns=["lineage", "taxon"]).to_csv(
        os.path.join(args.outdir, "cps_recombinant_taxa.csv"), index=False)
    if block_rows:
        pd.DataFrame(block_rows).to_csv(os.path.join(args.outdir, "cps_blocks.csv"), index=False)
    print(df.drop(columns=["r_m_method"], errors="ignore").to_string(index=False))
    print(f"\nWrote {os.path.join(args.outdir, 'lineage_rm.csv')} and trees/<lineage>.nwk")


# ----------------------------------------------------------------------------
# Stages: prepare and run (for lineages that still need a Gubbins run)
# ----------------------------------------------------------------------------
def prepare(args, table, lineages):
    os.makedirs(args.results_root, exist_ok=True)
    found = {l: set() for l in lineages}
    folders = {l: os.path.join(args.results_root, l) for l in lineages}
    for l in lineages:
        os.makedirs(folders[l], exist_ok=True)
    if args.alignment:
        id2lin = {i: l for i, l in zip(table.isolate_id, table.lineage) if l in found}
        handles = {l: open(os.path.join(folders[l], f"{l}.aln.fasta"), "w") for l in lineages}
        try:
            for rid, seq in read_fasta_records(args.alignment):
                l = id2lin.get(rid)
                if l:
                    write_fasta_record(handles[l], rid, seq)
                    found[l].add(rid)
        finally:
            for fh in handles.values():
                fh.close()
    elif args.aln_dir:
        for l in lineages:
            for ext in ALN_EXT:
                cand = os.path.join(args.aln_dir, l + ext)
                if os.path.exists(cand):
                    shutil.copyfile(cand, os.path.join(folders[l], f"{l}.aln.fasta"))
                    found[l] = set(fasta_headers(cand))
                    break
    rows = []
    for l in lineages:
        n = len(found[l])
        aln = os.path.join(folders[l], f"{l}.aln.fasta")
        n_var = count_variable_sites(aln) if n >= 4 and os.path.getsize(aln) > 0 else np.nan
        status = "ready"
        if n < 4:
            status = "skipped: fewer than 4 sequences found"
        elif n_var < args.min_variable_sites:
            status = f"skipped: only {n_var} variable sites"
        rows.append(dict(lineage=l, genomes_in_alignment=n, variable_sites=n_var, status=status))
        if args.cps_start and args.cps_end and status == "ready":
            d = os.path.join(folders[l], "cps_masked")
            os.makedirs(d, exist_ok=True)
            mask_region(aln, os.path.join(d, f"{l}.cps_masked.aln.fasta"), args.cps_start, args.cps_end)
    st = pd.DataFrame(rows)
    st.to_csv(os.path.join(args.outdir, "lineage_status.csv"), index=False)
    print(st.to_string(index=False))
    return st


def gubbins_command(args, prefix, aln_name):
    cmd = [args.gubbins_exe, "-p", prefix, "--threads", str(args.threads)]
    if args.tree_builder:
        cmd += ["--tree-builder", args.tree_builder]
    if args.gubbins_args:
        cmd += shlex.split(args.gubbins_args)
    return cmd + [aln_name]


def run_one(job):
    folder, prefix, cmd, force = job
    if not force and os.path.exists(os.path.join(folder, f"{prefix}.final_tree.tre")):
        return folder, "already done"
    log_path = os.path.join(folder, f"{prefix}.stdout.log")
    with open(log_path, "w") as log:
        res = subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    ok = res.returncode == 0 and os.path.exists(os.path.join(folder, f"{prefix}.final_tree.tre"))
    if ok:
        return folder, "ok"
    with open(log_path, errors="replace") as fh:
        tail = " | ".join(x.strip() for x in fh.read().strip().splitlines()[-6:] if x.strip())
    return folder, f"FAILED (exit {res.returncode}); see {prefix}.stdout.log. Last lines: {tail}"


def run_all(args, status_df):
    jobs, lines = [], ["#!/usr/bin/env bash", "set -u"]
    for _, r in status_df.iterrows():
        if r["status"] != "ready":
            continue
        l = r["lineage"]
        folder = os.path.join(args.results_root, l)
        cmd = gubbins_command(args, l, f"{l}.aln.fasta")
        jobs.append((folder, l, cmd, args.force))
        lines.append(f'(cd "{folder}" && {" ".join(shlex.quote(c) for c in cmd)} > {l}.stdout.log 2>&1)')
        if args.cps_start and args.cps_end:
            sub = os.path.join(folder, "cps_masked")
            cmd2 = gubbins_command(args, f"{l}_cps_masked", f"{l}.cps_masked.aln.fasta")
            jobs.append((sub, f"{l}_cps_masked", cmd2, args.force))
            lines.append(f'(cd "{sub}" && {" ".join(shlex.quote(c) for c in cmd2)} > {l}_cps_masked.stdout.log 2>&1)')
    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "run_gubbins_commands.sh"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    if args.no_run:
        print("--no-run: commands written to run_gubbins_commands.sh; nothing executed.")
        return
    if shutil.which(args.gubbins_exe) is None:
        sys.exit(f"Cannot find '{args.gubbins_exe}' on PATH; activate the Gubbins environment or use --no-run.")
    with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for folder, msg in ex.map(run_one, jobs):
            print(f"  {folder}: {msg}")



def rerun_noref(args, table, lineages):
    """Write lineage alignments without the reference sequence (taken from the
    existing results) into a new results root and run Gubbins there."""
    root = args.noref_root or args.results_root.rstrip("/\\") + ("_noref_cpsmask" if args.mask_cps else "_noref")
    cps_map = load_cps_table(args.cps_table) if args.cps_table else {}
    if args.mask_cps and not (cps_map or (args.cps_start and args.cps_end)):
        sys.exit("--mask-cps needs --cps-table (or --cps-start and --cps-end)")
    exclude = {x.strip() for x in args.exclude_ids.split(",") if x.strip()}
    rows = []
    for l in lineages:
        d = discover(args.results_root, l)
        if not d["alignment"]:
            print(f"  {l}: no existing alignment found, skipped")
            continue
        folder = os.path.join(root, l)
        os.makedirs(folder, exist_ok=True)
        dst = os.path.join(folder, f"{l}.aln.fasta")
        n = 0
        with open(dst, "w") as out:
            for rid, seq in read_fasta_records(d["alignment"]):
                if rid in exclude:
                    continue
                if args.mask_cps:
                    cs, ce = cps_for(args, l, cps_map)
                    if cs and ce:
                        b = bytearray(seq)
                        b[cs - 1:ce] = b"N" * (min(ce, len(b)) - cs + 1)
                        seq = bytes(b)
                    elif n == 0:
                        print(f"  {l}: no cps coordinates, alignment left unmasked")
                write_fasta_record(out, rid, seq)
                n += 1
        status = "ready" if n >= 4 else "skipped: fewer than 4 sequences"
        rows.append(dict(lineage=l, genomes_in_alignment=n, status=status))
    st = pd.DataFrame(rows)
    os.makedirs(args.outdir if args.outdir != args.results_root else root, exist_ok=True)
    st.to_csv(os.path.join(root, "lineage_status.csv"), index=False)
    print(st.to_string(index=False))
    args.results_root = root
    args.outdir = root
    run_all(args, st)
    print(f"\nWhen the runs finish, summarise them with:  --results-root {root} --stage collect")

# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lineage-table", required=True)
    ap.add_argument("--results-root", default="gubbins_by_lineage",
                    help="folder containing one subfolder per lineage (existing or to be created)")
    ap.add_argument("--outdir", default=None, help="where summaries and trees are written (default: results root)")
    ap.add_argument("--stage", choices=["audit", "collect", "prepare", "run", "all", "rerun-noref"], default="audit")
    ap.add_argument("--min-genomes", type=int, default=11, help="keep lineages with >= this many genomes (paper: more than 10, i.e. 11)")
    ap.add_argument("--min-variable-sites", type=int, default=10)
    ap.add_argument("--lineages", help="comma-separated subset, e.g. ST15,ST147")
    ap.add_argument("--alignment", help="combined alignment (prepare stage)")
    ap.add_argument("--aln-dir", help="directory of <lineage>.fasta alignments (prepare stage)")
    ap.add_argument("--tip-map", help="optional CSV: tree tip label, isolate_id")
    ap.add_argument("--reference-id", default="Reference", help="ID of the reference sequence in the alignments/trees")
    ap.add_argument("--exclude-ids", default="Reference", help="IDs dropped by --stage rerun-noref (comma-separated)")
    ap.add_argument("--mask-cps", action="store_true",
                    help="with --stage rerun-noref: replace the capsule locus (from --cps-table) with N in every "
                         "sequence, to estimate r/m without the capsule locus (written to <results-root>_noref_cpsmask)")
    ap.add_argument("--noref-root", help="results root written by --stage rerun-noref (default <results-root>_noref)")
    ap.add_argument("--keep-reference-branch", dest="exclude_reference_branch", action="store_false",
                    help="use r/m from all branches (default excludes the branch leading to the reference)")
    ap.add_argument("--strip-regex", default=r"(\.fasta|\.fa|\.fna|\.fas|\.contigs|_contigs)$",
                    help="suffix removed from tip labels when matching table IDs")
    ap.add_argument("--rec-col", help="per_branch_statistics column with SNPs in recombination")
    ap.add_argument("--mut-col", help="per_branch_statistics column with point-mutation SNPs")
    ap.add_argument("--count-sites", action="store_true", help="also count variable sites in each lineage alignment (slower)")
    ap.add_argument("--cps-table", help="CSV of per-lineage capsule-locus coordinates (lineage, start, end)")
    ap.add_argument("--cps-max-taxa-frac", type=float, default=0.5,
                    help="capsule-locus blocks shared by more than this fraction of a lineage are treated as basal "
                         "(reference artefact) and not used to flag switches")
    ap.add_argument("--cps-start", type=int)
    ap.add_argument("--cps-end", type=int)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--tree-builder")
    ap.add_argument("--gubbins-args")
    ap.add_argument("--gubbins-exe", default="run_gubbins.py")
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.set_defaults(exclude_reference_branch=True)
    args = ap.parse_args()
    if bool(args.cps_start) != bool(args.cps_end):
        ap.error("give both --cps-start and --cps-end")
    args.outdir = args.outdir or args.results_root

    table = pd.read_csv(args.lineage_table, encoding="utf-8-sig")
    id_col = "isolate_id" if "isolate_id" in table.columns else table.columns[0]
    lin_col = "lineage" if "lineage" in table.columns else table.columns[1]
    table = table.rename(columns={id_col: "isolate_id", lin_col: "lineage"})
    table["isolate_id"] = table["isolate_id"].astype(str)
    table["lineage"] = table["lineage"].astype(str)
    table = table.drop_duplicates("isolate_id")
    lineages, counts = select_lineages(table, args.min_genomes, args.lineages)
    print(f"{len(lineages)} lineages with >= {args.min_genomes} genomes: {', '.join(lineages)}\n")

    if args.stage in ("prepare", "all"):
        st = prepare(args, table, lineages)
        if args.stage == "all":
            run_all(args, st)
    elif args.stage == "run":
        st = pd.read_csv(os.path.join(args.outdir, "lineage_status.csv"))
        run_all(args, st)
    if args.stage == "audit":
        audit(args, table, lineages, counts)
    if args.stage == "rerun-noref":
        rerun_noref(args, table, lineages)
    if args.stage == "collect" or (args.stage == "all" and not args.no_run):
        collect(args, table, lineages)


if __name__ == "__main__":
    main()
