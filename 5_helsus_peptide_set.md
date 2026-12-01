# Per-copy FASTAs for the HelSus exendin family, named relative to GCGL

**Scope.** Takes the six intact exendin-family copies TOGA2 annotates in *Heloderma
suspectum* and writes one FASTA per copy into
`${OUT}/datasets/peptide_binding/peptides/`, under names fixed by position in the array
rather than by TOGA2 tip name. Input is step 4's output only (`4b_collect_toga2_exendins.py`
run with `--include-paralogs --status FI,I`); nothing is added by hand and no sequence is
edited.

**GCGL is already in the set — it is the gene the earlier docs call "anc".**
`LOC_00012323` encodes a mature peptide 90% identical to the published zebra finch GCGL
(`2d_assign_nomenclature.py` verdict: *GCGL-type, 3 differences*). So no script revision is
needed to bring GCGL in, and "anc" is not labelled relative to GCGL: it **is** GCGL, and it
is the anchor the other copies are labelled against. Its file is `HelSus_GCGL.fa`.

## Naming rule
- The GCGL ortholog is the anchor.
- Copies on the **AQP5 side** of the anchor take `A`, `B`, `C` … counting outward.
- Copies on the **SLC4A8 side** take `Z`, `Y`, `X` … counting outward.
- A copy whose mature peptide matches a published exendin **exactly** is named for that
  peptide instead, but **it still consumes its letter slot**. The letters are therefore a
  positional index of the array, not a running count of the unnamed copies. If you would
  rather the letters run consecutively over unnamed copies only, that is a change to the
  slot loop in `5a_export_named_peptides.py`, not to this protocol.
- Only exact matches get a peptide name. Everything else keeps its letter, however close it
  comes; `exendinZ` below is the closest near-miss at 45% and stays a letter.

The AQP5 side is the higher-coordinate side on chr2. This follows from the older `A`/`S`
handles: `A038`, `A076` and `A126` sit 38, 75 and 124 kb above the anchor, `S118` and `S379`
sit 118 and 379 kb below it. Confirm it once against AQP5 itself before you rely on it:

```
awk -F'\t' '$2=="HelSus" && $5 ~ /LOC_00012326/ {print $1,$10,$11,$12}' \
    toga2_exendins_intact_paralogs/tips.tsv
```
If AQP5 comes back *below* the anchor, add `--aqp5-side lower` to step 2 and the letters
reverse.

## The six copies
| Copy | chr2 coordinate | Slot | File | 2d verdict |
|---|---|---|---|---|
| S379 | 189,110,176 (−) | Y | `HelSus_exendinY.fa` | no published match (closest GCG, 63%) |
| S118 | 189,371,236 (−) | Z | `HelSus_exendinZ.fa` | no published match (closest exendin-2, 45%) |
| **ANC** | 189,489,482 (−) | anchor | `HelSus_GCGL.fa` | GCGL-type, 3 differences (90%) |
| A038 | 189,527,255 (+) | A | `HelSus_exendinA.fa` | no published match (closest GLP-1, 58%) |
| A076 | 189,564,066 (+) | B | `HelSus_exendin2.fa` | **encodes published exendin-2 exactly** |
| A126 | 189,613,335 (+) | C | `HelSus_exendin4.fa` | **encodes published exendin-4 exactly** |

**`exendinY` is the one to watch.** It is the only copy with TOGA2 status `I` rather than
`FI`, and its model has no start codon — it begins partway into the signal peptide, so it is
76 aa where the others are 75–108. For a binding dataset either drop it or rebuild its 5′ end
from the genome; the TOGA2 projection will not give you a full precursor.

## Set up environment
```
sinteractive

source myconda
mamba activate exendin_env

PROJDIR=/data/Wilson_Lab/projects/GLP1_evolution/
SCRIPTDIR=${PROJDIR}/scripts/Exendin_evolution
OUT=${PROJDIR}/analyses/toga2_exendin_tree
PEPDIR=${OUT}/datasets/peptide_binding/peptides

cd ${SCRIPTDIR}
git pull

mkdir -p ${PEPDIR}
cd ${OUT}
```

## 1. Confirm the two exact assignments
The `--confident` argument in step 2 must not be taken on trust: it is the only place a
published name enters, and it is keyed on coordinates. Regenerate the verdicts and read them.

```
seqkit translate --trim toga2_exendins_intact_paralogs/exendin_cds.fa \
    > toga2_exendins_intact_paralogs/exendin_translated.fa

python3 ${SCRIPTDIR}/2d_assign_nomenclature.py \
    --query toga2_exendins_intact_paralogs/exendin_translated.fa \
    --reference ${SCRIPTDIR}/2_reference_peptides.fa \
    --out-prefix helsus_nomenclature

awk -F'\t' 'NR==1 || $1 ~ /^HelSus/ {print $1"\t"$6"\t"$7"\t"$11}' \
    helsus_nomenclature_assignments.tsv
```
Check:
- **Exactly two rows at 100% identity**, one exendin-2 and one exendin-4. If a third copy
  comes back at 100%, the array has another published peptide in it and the table above is
  out of date — stop and resolve it before exporting.
- **The GCGL row is the anchor gene.** Its `best_match` should be `GCGL_mature` and its
  `verdict` should not be an exact match to any exendin.

## 2. Write one file per copy
```
python3 ${SCRIPTDIR}/5a_export_named_peptides.py \
    --tips toga2_exendins_intact_paralogs/tips.tsv \
    --fasta toga2_exendins_intact_paralogs/exendin_aa.fa \
    --species HelSus \
    --anchor-gene LOC_00012323 --anchor-name GCGL \
    --confident 189564066=exendin2,189613335=exendin4 \
    --outdir ${PEPDIR}

ls ${PEPDIR}
```
Run it with `--dry-run` first to see the plan without writing anything.

**Which sequence goes in the files.** `--fasta` decides, and the file names do not change:
- `exendin_aa.fa` — the full precursor protein. This is the default for a `peptide_binding`
  dataset.
- `exendin_cds.fa` — the nucleotide CDS, final stop already removed by 4b.
- `helsus_nomenclature_assignments.tsv` column 2 holds the **mature** peptide if the binding
  work needs the cleaved product rather than the precursor. That is a different input shape,
  so say the word and I will add a `--mature` switch that reads it.

Check:
- **Seven files**: six `HelSus_*.fa` plus `manifest.tsv`.
- **`manifest.tsv` slot column** reads `-`, `A`, `B`, `C`, `Z`, `Y`. A gap in the letters on
  one side means a copy was dropped upstream by `--status`/`--min-cds` in 4b.
- **Six distinct coordinates.** 4b emits one tip per TOGA2 `q_gene`, so a projection listed
  under two `q_gene` IDs appears twice; `5a` deduplicates on `projection`. If the manifest
  shows a repeated coordinate the deduplication missed something.

## 3. Verify the files against their source
```
cd ${PEPDIR}
grep -c '>' *.fa | grep -v ':1$' || echo "ok: one record per file"
seqkit fx2tab -n -l *.fa
md5sum <(seqkit seq -s HelSus_exendin2.fa) \
       <(seqkit grep -p HelSus_EX2_EX3_4ac ${OUT}/toga2_exendins_intact_paralogs/exendin_aa.fa | seqkit seq -s)
```
The two checksums must agree: `5a` copies sequence through unmodified and only rewrites
headers. Repeat for any copy you want to spot-check, taking the source tip name from the
manifest's `source_tip` column.

## 4. The script
Save as `${SCRIPTDIR}/5a_export_named_peptides.py`.

```python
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
```
