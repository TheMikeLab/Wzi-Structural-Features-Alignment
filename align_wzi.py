#!/usr/bin/env python3
"""
Standalone Wzi alignment step (run on the Mac, in Terminal).

  wzi_loci.csv   (KL_type, Wzi_CDS columns)  \
  KPPR1_wzi.faa  (reference, protein or CDS)  }-> translate -> MAFFT -> wzi_aligned.faa
                                             /

Uses only the Python standard library (no Biopython needed) plus MAFFT.
The output is what wzi_loop_conservation_KL.R expects as ALIGNED_FILE
(set RUN_MAFFT <- FALSE in that script when you use this).

Usage (defaults shown):
  python3 align_wzi.py
  python3 align_wzi.py --csv wzi_loci.csv --ref KPPR1_wzi.faa --out wzi_aligned.faa
  python3 align_wzi.py --mafft /path/to/mafft          # if mafft is not on PATH
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys

# ── settings that mirror the R script ────────────────────────────────────────
REF_NAME = "KPPR1"
KL_COL = "KL_type"
CDS_COL = "Wzi_CDS"
ALT_STARTS = {"GTG", "TTG", "CTG", "ATT", "ATC", "ATA"}

# ── standard genetic code ────────────────────────────────────────────────────
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[i]
         for i, (a, b, c) in enumerate((a, b, c) for a in _B for b in _B for c in _B)}
_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def internal_stop(p):
    return "*" in p.rstrip("*")


def cds_to_protein(cds, name=""):
    """Same logic as cds_to_protein() in the R script."""
    cds = re.sub(r"[^ACGTN]", "", cds.upper())
    if len(cds) % 3:
        print(f"WARNING {name}: CDS length not a multiple of 3; "
              f"trimming {len(cds) % 3} nt", file=sys.stderr)
        cds = cds[:len(cds) - len(cds) % 3]
    p = translate(cds)
    if internal_stop(p):
        rc = revcomp(cds)
        p_rc = translate(rc)
        if not internal_stop(p_rc):
            print(f"  {name}: reverse-complemented CDS")
            p, cds = p_rc, rc
        else:
            print(f"WARNING {name}: internal stop codon(s) in both "
                  f"orientations; keeping forward frame", file=sys.stderr)
    if cds[:3] in ALT_STARTS:          # GTG/TTG/... are read as Met
        p = "M" + p[1:]
    return p.rstrip("*")


def read_reference(path):
    with open(path) as fh:
        seq = "".join(l.strip() for l in fh if not l.startswith(">")).upper()
    seq = re.sub(r"[^A-Z*]", "", seq)
    if re.fullmatch(r"[ACGTN]+", seq):
        print("Reference looks like nucleotide sequence -- translating")
        return cds_to_protein(seq, REF_NAME)
    return seq.rstrip("*")


def natural_key(name):
    m = re.search(r"\d+", name)
    return (int(m.group()) if m else 10**9, name)


def make_unique(names):
    seen, out = {}, []
    for n in names:
        if n in seen:
            seen[n] += 1
            out.append(f"{n}.{seen[n]}")
        else:
            seen[n] = 0
            out.append(n)
    return out


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default="wzi_loci.csv")
    ap.add_argument("--ref", default="KPPR1_wzi.faa")
    ap.add_argument("--unaligned", default="wzi_proteins_unaligned.faa")
    ap.add_argument("--out", default="wzi_aligned.faa")
    ap.add_argument("--mafft", default=None, help="path to mafft (default: find on PATH)")
    ap.add_argument("--mafft-args", default="--auto --thread -1")
    args = ap.parse_args()

    mafft = args.mafft or shutil.which("mafft")
    if not mafft:
        sys.exit("mafft not found. Activate your conda env or pass --mafft /path/to/mafft")

    # KL table -> proteins
    with open(args.csv, newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh)]
    if not rows or KL_COL not in rows[0] or CDS_COL not in rows[0]:
        sys.exit(f"CSV needs '{KL_COL}' and '{CDS_COL}' columns; found: "
                 f"{list(rows[0].keys()) if rows else 'no rows'}")
    rows = [r for r in rows if (r[CDS_COL] or "").strip()]
    rows.sort(key=lambda r: natural_key(r[KL_COL]))
    names = make_unique([r[KL_COL] for r in rows])

    print(f"Translating {len(rows)} CDS sequences...")
    prots = [(n, cds_to_protein(r[CDS_COL], n)) for n, r in zip(names, rows)]

    ref = read_reference(args.ref)
    print(f"Reference {REF_NAME}: {len(ref)} aa")

    write_fasta(args.unaligned, [(REF_NAME, ref)] + prots)   # reference first
    print(f"Wrote {args.unaligned} ({len(prots) + 1} sequences)")

    # MAFFT
    cmd = [mafft] + args.mafft_args.split() + [args.unaligned]
    print("Running:", " ".join(cmd), ">", args.out)
    with open(args.out, "w") as out:
        res = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        sys.exit(f"MAFFT failed (exit {res.returncode}):\n{res.stderr}")
    print(f"Done. Alignment written to {args.out}")


if __name__ == "__main__":
    main()
