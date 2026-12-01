#!/usr/bin/env python3
"""
Write one FASTA per exendin-family copy in one species, named by position
relative to GCGL (5_helsus_peptide_set.md).

Naming rule
  The GCGL ortholog is the anchor (--anchor-gene, the gene previously called
  "anc"). Copies on the AQP5 side of it take letters A, B, C ... outward;
  copies on the SLC4A8 side take Z, Y, X ... outward. A copy whose mature
  peptide matches a published exendin exactly is named for that peptide
  instead (--confident), but it still consumes its letter slot, so the letters
  stay a positional index of the array rather than a count of unnamed copies.

Input is the tips table and FASTA written by 4b_collect_toga2_exendins.py.
Rows are deduplicated by projection: 4b emits one tip per TOGA2 q_gene, so a
projection listed under two q_genes appears twice and is one locus, not two.

Read-only on --tips and --fasta. Writes only to --outdir.

Usage
  python3 5a_export_named_peptides.py \
      --tips toga2_exendins_intact_paralogs/tips.tsv \
      --fasta toga2_exendins_intact_paralogs/exendin_aa.fa \
      --confident 189564066=exendin2,189613335=exendin4 \
      --outdir ${OUT}/datasets/peptide_binding/peptides

Outputs (--outdir)
  <prefix>_<name>.fa   one record per copy
  manifest.tsv         name, letter slot, coordinates, projection, status, source tip
"""
import argparse, os, sys
from collections import OrderedDict

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def read_tips(path, species):
    rows, seen = [], set()
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            t = line.rstrip("\n").split("\t")
            if len(t) < len(hdr):
                continue
            r = {c: t[ix[c]] for c in hdr}
            if r["query"] != species or r["included"] != "yes":
                continue
            if r["projection"] in seen:          # same locus under two q_genes
                continue
            seen.add(r["projection"])
            r["q_start"], r["q_end"] = int(r["q_start"]), int(r["q_end"])
            rows.append(r)
    return rows


def read_fasta(path):
    out, name, buf = OrderedDict(), None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        out[name] = "".join(buf)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tips", required=True, help="tips.tsv from 4b")
    ap.add_argument("--fasta", required=True, help="exendin_aa.fa or exendin_cds.fa from 4b")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--species", default="HelSus", help="value of the query column")
    ap.add_argument("--prefix", default=None, help="file name prefix (default: --species)")
    ap.add_argument("--anchor-gene", default="LOC_00012323",
                    help="reference gene of the GCGL ortholog (the old 'anc')")
    ap.add_argument("--anchor-name", default="GCGL")
    ap.add_argument("--confident", default="",
                    help="comma list of <q_start>=<name>, for copies that encode a "
                         "published peptide exactly (from 2d_assign_nomenclature.py)")
    ap.add_argument("--aqp5-side", choices=["higher", "lower"], default="higher",
                    help="which coordinate direction from the anchor is the AQP5 side; "
                         "that side gets A,B,C and the other gets Z,Y,X")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    prefix = a.prefix or a.species

    rows = read_tips(a.tips, a.species)
    if not rows:
        sys.exit(f"[error] no included rows for query '{a.species}' in {a.tips}")
    seqs = read_fasta(a.fasta)

    conf = {}
    for kv in filter(None, (x.strip() for x in a.confident.split(","))):
        k, _, v = kv.partition("=")
        conf[int(k)] = v

    anchors = [r for r in rows if a.anchor_gene in r["ref_genes"].split(",")]
    if len(anchors) != 1:
        sys.exit(f"[error] expected exactly 1 anchor ({a.anchor_gene}), found {len(anchors)}")
    anchor = anchors[0]
    if anchor["q_start"] in conf:
        sys.exit("[error] the anchor is in --confident; it is GCGL, not an exendin copy")

    aqp5 = [r for r in rows if r is not anchor and
            ((r["q_start"] > anchor["q_start"]) == (a.aqp5_side == "higher"))]
    slc4a8 = [r for r in rows if r is not anchor and r not in aqp5]
    aqp5.sort(key=lambda r: r["q_start"], reverse=(a.aqp5_side == "lower"))
    slc4a8.sort(key=lambda r: r["q_start"], reverse=(a.aqp5_side == "higher"))
    if len(aqp5) > 26 or len(slc4a8) > 26:
        sys.exit("[error] more than 26 copies on one side; the letter scheme is exhausted")

    plan = [(anchor, "-", a.anchor_name)]
    for side, letters in ((aqp5, LETTERS), (slc4a8, LETTERS[::-1])):
        for i, r in enumerate(side):
            slot = letters[i]
            plan.append((r, slot, conf.get(r["q_start"], f"exendin{slot}")))

    names = [n for _, _, n in plan]
    if len(set(names)) != len(names):
        sys.exit(f"[error] duplicate output names: {names}")

    missing = [r["tip"] for r, _, _ in plan if r["tip"] not in seqs]
    if missing:
        sys.exit(f"[error] not in {a.fasta}: {', '.join(missing)}")

    if not a.dry_run:
        os.makedirs(a.outdir, exist_ok=True)
    man = ["\t".join(["name", "file", "slot", "coords", "strand", "projection",
                      "status", "len", "source_tip"])]
    for r, slot, name in plan:
        fn = f"{prefix}_{name}.fa"
        coords = f'{r["q_chrom"]}:{r["q_start"]}-{r["q_end"]}'
        seq = seqs[r["tip"]]
        head = f'{prefix}_{name} {coords}({r["q_strand"]}) {r["projection"]} {r["status"]}'
        if not a.dry_run:
            with open(os.path.join(a.outdir, fn), "w") as fh:
                fh.write(f">{head}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        man.append("\t".join([f"{prefix}_{name}", fn, slot, coords, r["q_strand"],
                              r["projection"], r["status"], str(len(seq)), r["tip"]]))
    if not a.dry_run:
        with open(os.path.join(a.outdir, "manifest.tsv"), "w") as fh:
            fh.write("\n".join(man) + "\n")
    print("\n".join(man))
    print(f'[info] {len(plan)} copies: 1 anchor, {len(aqp5)} AQP5 side, '
          f'{len(slc4a8)} SLC4A8 side{" (dry run)" if a.dry_run else ""}', file=sys.stderr)


if __name__ == "__main__":
    main()