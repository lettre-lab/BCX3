#!/usr/bin/env python3
"""Assemble the allele-frequency table that fst_fast.R consumes, from the
chunked gnomAD v4.1 genome extraction produced by 06.fetch_gnomad.sh.

Usage: build_af_tsv.py <ids_file> <chunk_out_dir> <out.tsv>

Matching is by (chrom, pos, {ref, alt}) IGNORING allele order, because Nei/WC
Fst is invariant to which allele is called reference. Per-population sample
sizes are the fixed gnomAD v4.1 joint counts, identical to the previous round so
lead, null and buddy Fst stay on one footing.
"""
import sys
import glob
import os

# bcftools output columns (0-based) after CHROM POS REF ALT:
#  4/5 ami, 6/7 remaining(oth), 8/9 afr, 10/11 sas, 12/13 asj,
#  14/15 fin, 16/17 amr, 18/19 nfe, 20/21 eas, 22/23 total
POP_ACAN = [
    ("afamifloat64", 4, 5),
    ("afothfloat64", 6, 7),
    ("afafrfloat64", 8, 9),
    ("afsasfloat64", 10, 11),
    ("afasjfloat64", 12, 13),
    ("affinfloat64", 14, 15),
    ("afamrfloat64", 16, 17),
    ("afnfefloat64", 18, 19),
    ("afeasfloat64", 20, 21),
]
TOT_AC, TOT_AN = 22, 23
NCONST = {"ntotal": 807162, "nami": 456, "noth": 31712, "nafr": 37545,
          "nsas": 45546, "nasj": 14804, "nfin": 32026, "namr": 30019,
          "neur": 590031, "neas": 22448}
AF_COLS = ["aftotalfloat64"] + [c[0] for c in POP_ACAN]
N_COLS = ["ntotal", "nami", "noth", "nafr", "nsas", "nasj", "nfin",
          "namr", "neur", "neas"]
HEADER = ["variant_id"] + AF_COLS + N_COLS
NTAIL = "\t".join(str(NCONST[c]) for c in N_COLS)


def af(ac, an):
    try:
        ac = float(ac)
        an = float(an)
        return repr(ac / an) if an > 0 else ""
    except ValueError:
        return ""


def key_of(chrom, pos, a1, a2):
    """Order-independent allele key, as a single string to keep memory low."""
    lo, hi = (a1, a2) if a1 <= a2 else (a2, a1)
    return "%s:%s:%s:%s" % (chrom, pos, lo, hi)


def main(ids_file, chunk_dir, out_path):
    wanted = {}
    with open(ids_file) as fh:
        for line in fh:
            vid = line.strip()
            if not vid:
                continue
            vid = vid.replace(":", "-")
            c, pos, ref, alt = vid.split("-")
            wanted[key_of(c, pos, ref, alt)] = vid
    sys.stderr.write("wanted variants: %d\n" % len(wanted))

    seen = set()
    files = sorted(glob.glob(os.path.join(chunk_dir, "*.tsv")))
    sys.stderr.write("gnomAD chunk files: %d\n" % len(files))

    with open(out_path, "w") as o:
        o.write("\t".join(HEADER) + "\n")
        for f in files:
            with open(f) as fh:
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 24:
                        continue
                    chrom = p[0][3:] if p[0].startswith("chr") else p[0]
                    vid = wanted.get(key_of(chrom, p[1], p[2], p[3]))
                    if vid is None or vid in seen:
                        continue
                    seen.add(vid)
                    row = [vid, af(p[TOT_AC], p[TOT_AN])]
                    row.extend(af(p[ai], p[ni]) for _, ai, ni in POP_ACAN)
                    o.write("\t".join(row) + "\t" + NTAIL + "\n")

    sys.stderr.write("%s: %d/%d variants matched in gnomAD genomes (%.1f%%)\n"
                     % (out_path, len(seen), len(wanted),
                        100.0 * len(seen) / max(len(wanted), 1)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
