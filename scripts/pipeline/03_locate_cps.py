#!/usr/bin/env python3
"""
Find the capsule locus (cps) in the reference each lineage was aligned to, and write
cps_coordinates.csv (lineage,start,end,k_locus,coverage_pct,identity_pct) for
run_gubbins_by_lineage.py --cps-table.

Why: Gubbins reports recombination blocks in alignment coordinates, which are the
coordinates of the Snippy reference (core.ref.fa in each lineage folder). Your lineages
were aligned to different references (alignment lengths differ), so each lineage needs
its own cps start/end.

Needs blastn on PATH and the Kaptive K-locus database GenBank file, e.g.
    <kaptive install>/reference_database/Klebsiella_k_locus_primary_reference.gbk
(in Kaptive 3: kaptive/data/Klebsiella_k_locus_primary_reference.gbk). No Biopython.

    python locate_cps.py --results-root bactinspector_analysis --kaptive-gbk KpSC_k_locus.gbk
"""
import importlib, subprocess, sys
def _ensure(pkgs):   # install missing Python packages automatically
    for mod, pip_name in pkgs.items():
        try:
            importlib.import_module(mod)
        except ImportError:
            print(f"Installing missing Python package: {pip_name}", file=sys.stderr)
            subprocess.check_call([sys.executable, "-m", "pip", "install", pip_name])
_ensure({'Bio': 'biopython', 'pandas': 'pandas'})

import argparse, os, subprocess, sys, tempfile
from collections import defaultdict


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        elif line:
            seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def read_gbk_loci(path):
    """Yield (locus_name, sequence) from a GenBank file (LOCUS ... ORIGIN ... //)."""
    name, seq, in_seq = None, [], False
    for line in open(path):
        if line.startswith("LOCUS"):
            name, seq, in_seq = line.split()[1], [], False
        elif line.startswith("ORIGIN"):
            in_seq = True
        elif line.startswith("//"):
            if name and seq:
                yield name, "".join(seq).upper()
            name, seq, in_seq = None, [], False
        elif in_seq:
            seq.append("".join(c for c in line if c.isalpha()))


def best_locus_span(hits, min_pident, window):
    """hits: (locus, pident, length, sstart, send) -> best locus and its span on the subject."""
    by = defaultdict(list)
    for q, pid, ln, s1, s2 in hits:
        if pid >= min_pident:
            by[q].append((min(s1, s2), max(s1, s2), ln, pid))
    best = None
    for q, hs in by.items():
        anchor = max(hs, key=lambda h: h[2])                       # longest hit anchors the cluster
        near = [h for h in hs if h[1] >= anchor[0] - window and h[0] <= anchor[1] + window]
        covered = sum(h[2] for h in near)
        if best is None or covered > best[1]:
            best = (q, covered, min(h[0] for h in near), max(h[1] for h in near),
                    sum(h[3] * h[2] for h in near) / covered)
    return best


def _ensure_blast():
    import shutil
    if shutil.which("blastn"):
        return
    print("blastn not found; trying: conda install -c bioconda blast", file=sys.stderr)
    r = subprocess.run(["conda", "install", "-y", "-c", "conda-forge", "-c", "bioconda", "blast"])
    if r.returncode != 0 or not shutil.which("blastn"):
        sys.exit("blastn is required. Run inside the 'snippy' conda env (scripts/pipeline/setup_envs.sh) or install BLAST+.")


def main():
    _ensure_blast()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-root", required=True)
    ap.add_argument("--kaptive-gbk", required=True)
    ap.add_argument("--ref-name", default="core.ref.fa", help="reference FASTA inside each lineage folder")
    ap.add_argument("--lineages", help="comma-separated subset; default: every subfolder with a reference")
    ap.add_argument("--min-pident", type=float, default=85.0)
    ap.add_argument("--window", type=int, default=100000, help="max gap (bp) joining hits into one locus")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(args.results_root, "cps_coordinates.csv")

    tmp = tempfile.mkdtemp()
    qfa = os.path.join(tmp, "loci.fa")
    n = 0
    with open(qfa, "w") as fh:
        for nm, sq in read_gbk_loci(args.kaptive_gbk):
            fh.write(f">{nm}\n{sq}\n"); n += 1
    if n == 0:
        sys.exit("No sequences found in the GenBank file.")
    print(f"{n} reference loci read from {args.kaptive_gbk}")

    lineages = ([x.strip() for x in args.lineages.split(",")] if args.lineages else
                sorted(d for d in os.listdir(args.results_root)
                       if os.path.exists(os.path.join(args.results_root, d, args.ref_name))))
    rows = []
    for l in lineages:
        ref = os.path.join(args.results_root, l, args.ref_name)
        if not os.path.exists(ref):
            print(f"{l}: {args.ref_name} not found, skipped"); continue
        contigs = [(nm, len(sq)) for nm, sq in read_fasta(ref)]
        offset, off = {}, 0
        for nm, ln in contigs:                      # Snippy concatenates contigs in file order
            offset[nm] = off; off += ln
        res = subprocess.run(["blastn", "-query", qfa, "-subject", ref, "-evalue", "1e-20",
                              "-outfmt", "6 qseqid sseqid pident length sstart send"],
                             capture_output=True, text=True)
        if res.returncode != 0:
            sys.exit(f"blastn failed: {res.stderr}")
        per_contig = defaultdict(list)
        for line in res.stdout.splitlines():
            q, s, pid, ln, s1, s2 = line.split("\t")
            per_contig[s].append((q, float(pid), int(ln), int(s1), int(s2)))
        cands = []
        for s, hits in per_contig.items():
            b = best_locus_span(hits, args.min_pident, args.window)
            if b:
                cands.append((b, s))
        if not cands:
            print(f"{l}: no capsule locus found in {ref}"); continue
        (q, cov, a, b, pid), s = max(cands, key=lambda c: c[0][1])
        row = dict(lineage=l, start=a + offset[s], end=b + offset[s], k_locus=q,
                   span_bp=b - a + 1, coverage_pct=round(100 * cov / (b - a + 1), 1),
                   identity_pct=round(pid, 1), ref_contig=s, ref_total_bp=off)
        rows.append(row)
        print(f"{l}: {q}  {row['start']}-{row['end']} ({row['span_bp']} bp, "
              f"coverage {row['coverage_pct']}%, identity {row['identity_pct']}%, ref {off} bp)")
    import csv
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["lineage", "start", "end", "k_locus", "span_bp",
                                           "coverage_pct", "identity_pct", "ref_contig", "ref_total_bp"])
        w.writeheader(); w.writerows(rows)
    print(f"\nWrote {out}. Check that span_bp is roughly 15-35 kb and coverage_pct is high.")


if __name__ == "__main__":
    main()
