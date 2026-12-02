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
PEPDIR=${PROJDIR}/datasets/peptide_binding/peptides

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

## 4. Troubleshoot exendin Y
This exendin was annotated as "I" in TOGA2 and I want to confirm that it isn't complete prior to excluding it in downstream analyses.

Investigate why TOGA2 said "I"
```
PROJ='LOC_00012325-mRNA-1#27768'
QDIR=${TOGADIR}/target_HelSus/query_HelSus

ls ${QDIR}/
grep -rl "$PROJ" ${QDIR}/ 2>/dev/null
grep -r "$PROJ" ${QDIR}/*inact* 2>/dev/null
```
Read the two HelSus annotations at the locus
```
# tips.tsv says chr2; the genome FASTA uses NC_139459.1
awk -F'\t' '$1=="NC_139459.1" && $4<189113500 && $5>189109700 && ($3=="gene"||$3=="mRNA"||$3=="CDS")' \
    ${HELSUS_NCBI_GFF} | cut -f3,4,5,7,9 | sed 's/;Dbxref.*product=/ | /; s/;.*//'

awk -F'\t' '$4<189113500 && $5>189109700 && ($3=="gene"||$3=="mRNA"||$3=="CDS")' \
    ${HELSUS_EVIANN_GFF} | cut -f1,3,4,5,7,9
```
Look for the ATG in the genome
```
awk -F'\t' -v p="$PROJ" '$4==p {print $1,$2,$3,$6,$10,$11,$12}' OFS='\t' \
    ${QDIR}/query_annotation.bed

# 60 bp upstream of the model's 5' end, on the gene's strand
GENOMEDIR=/data/Wilson_Lab/data/Exendin_Evolution/genomes
HELSUS_FASTA=${GENOMEDIR}/HelSus_GCF_057233095.1/ncbi_dataset/data/GCF_057233095.1/GCF_057233095.1_16-S_ref_genomic.fna

samtools faidx -i ${HELSUS_FASTA} NC_139459.1:189113008-189113307 | seqkit translate
```
Exclude it
```
rm /data/Wilson_Lab/projects/GLP1_evolution/analyses/toga2_exendin_tree/datasets/peptide_binding/peptides/HelSus_exendinY.fa
```