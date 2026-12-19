#!/usr/bin/env python3
"""
Build the two inputs the lineage pipeline needs from the isolate spreadsheet.

  1. lineage_isolate_table.csv   (columns isolate_id, lineage) from Sheet4 (ID -> ST),
     covering neonatal + background genomes (1,023).
  2. lineages/<ST>/<isolate_id>.fasta  symlinks, so 01_lineage_pipeline.sh can be run
     (only for lineages with more than --min-genomes genomes).

Usage (from the repository root)
  python3 scripts/pipeline/00_make_lineage_table.py \
      --xlsx data/neo_isolates_vaccine_paper.xlsx --fasta-dir /path/to/assemblies \
      --out-table data/lineage_isolate_table.csv --lineage-dir lineages
Assemblies must be named <isolate_id>.fasta (see the rename step in the README).
"""
import importlib, subprocess, sys
def _ensure(pkgs):   # install missing Python packages automatically
    for mod, pip_name in pkgs.items():
        try:
            importlib.import_module(mod)
        except ImportError:
            print(f"Installing missing Python package: {pip_name}", file=sys.stderr)
            subprocess.check_call([sys.executable, "-m", "pip", "install", pip_name])
_ensure({'pandas': 'pandas', 'openpyxl': 'openpyxl'})

import argparse, os, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--xlsx", default="data/neo_isolates_vaccine_paper.xlsx")
ap.add_argument("--sheet", default="Sheet4")
ap.add_argument("--out-table", default="data/lineage_isolate_table.csv")
ap.add_argument("--fasta-dir", help="folder of <isolate_id>.fasta assemblies; omit to write the table only")
ap.add_argument("--lineage-dir", default="lineages")
ap.add_argument("--min-genomes", type=int, default=10, help="lineages need MORE than this many genomes (paper: > 10)")
a = ap.parse_args()

t = pd.read_excel(a.xlsx, sheet_name=a.sheet, header=None, names=["isolate_id", "lineage"], dtype=str)
t = t.dropna().drop_duplicates("isolate_id")
t.to_csv(a.out_table, index=False)
n = t.groupby("lineage").size()
keep = n[n > a.min_genomes].index.tolist()
print(f"{len(t)} genomes; {len(keep)} lineages with > {a.min_genomes} genomes: {', '.join(sorted(keep))}")

if a.fasta_dir:
    missing = []
    for _, r in t[t.lineage.isin(keep)].iterrows():
        src = os.path.abspath(os.path.join(a.fasta_dir, r.isolate_id + ".fasta"))
        if not os.path.exists(src):
            missing.append(r.isolate_id); continue
        d = os.path.join(a.lineage_dir, r.lineage); os.makedirs(d, exist_ok=True)
        dst = os.path.join(d, r.isolate_id + ".fasta")
        if os.path.lexists(dst): os.remove(dst)
        os.symlink(src, dst)
    if missing:
        sys.exit(f"{len(missing)} assemblies not found in {a.fasta_dir}: {', '.join(missing[:10])} ...")
