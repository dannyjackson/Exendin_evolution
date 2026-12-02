#!/usr/bin/env python3
"""
Trim each per-copy precursor FASTA in the peptide directory to its mature
peptide and write the result to a new subdirectory (5_helsus_peptide_set.md).

Trimming rule
  N-terminus  The mature peptide begins at the His immediately C-terminal to
              the last dibasic site (KR/RR/KK/RK) upstream of the conserved
              core. His1 is invariant across the glucagon/secretin superfamily
              and is required for receptor activation, so it anchors the call.
              Verified against UniProt P26349: this rule returns exendin-4 as
              residues 48-86 without being told.
  C-terminus  (a) the next dibasic site downstream; if the residue before it is
              Gly, that Gly is the amidation donor, so it is dropped and the
              peptide is marked amidated;
              (b) failing that, a terminal Gly at the ORF end, treated the same
              way;
              (c) failing that, the ORF end, FLAGGED as unresolved. Resolve
              those by length and identity against the published peptides,
              i.e. 2d_assign_nomenclature.py run with 2_reference_peptides.fa.

The signal peptide is 5' of the propeptide and so plays no part in either
boundary; --min-start only stops a dibasic inside the signal region from being
mistaken for the processing site.

A C-terminus is not always unique: helospectin II is helospectin I without
Ser38, one precursor giving two mature products (JBC 259:11751). Where the
flags say unresolved, model the alternatives rather than picking one.

Read-only on --pepdir. Writes only to --pepdir/--subdir, and never over an
input file.

Usage
  python3 5b_trim_mature_peptides.py --pepdir ${PEPDIR}

Outputs (--pepdir/--subdir)
  <same basename as input>   one mature record per copy, header carries coords
  all_mature.fa              every mature peptide in one file
  manifest.tsv               name, span, length, amidation, C-term evidence, flags
"""
import argparse, glob, os, re, sys
from collections import OrderedDict

DIBASIC = re.compile(r"(KR|RR|KK|RK)")


def read_fasta(path):
    out, name, head, buf = OrderedDict(), None, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    out[name] = (head, "".join(buf))
                head = line[1:]
                name, buf = head.split()[0], []
            elif line:
                buf.append(line)
    if name:
        out[name] = (head, "".join(buf))
    return out


def trim(seq, min_start):
    """Return (start, end, amidated, evidence, flags); 1-based inclusive span."""
    flags = []
    sites = [(m.start(), m.end()) for m in DIBASIC.finditer(seq)]
    cands = [e for s, e in sites if e < len(seq) and seq[e] == "H" and e >= min_start]
    if not cands:
        return None, None, False, "none", ["NO_N_TERMINAL_HIS_AFTER_DIBASIC"]
    if len(cands) > 1:
        flags.append(f"MULTIPLE_N_TERM_CANDIDATES({len(cands)})")
    start = cands[0]
    downstream = [s for s, _ in sites if s > start + 5]
    if downstream:
        end = downstream[0]
        if seq[end - 1] == "G":
            return start + 1, end - 1, True, "dibasic+Gly", flags
        return start + 1, end, False, "dibasic", flags
    flags.append("NO_DOWNSTREAM_DIBASIC")
    if seq.endswith("G"):
        return start + 1, len(seq) - 1, True, "terminal_Gly", flags
    flags.append("C_TERMINUS_UNRESOLVED")
    return start + 1, len(seq), False, "orf_end", flags


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pepdir", required=True,
                    help="directory of per-copy precursor FASTAs written by 5a")
    ap.add_argument("--subdir", default="mature",
                    help="new subdirectory of --pepdir to write into (default: mature)")
    ap.add_argument("--pattern", default="*.fa",
                    help="glob for the input FASTAs inside --pepdir (default: *.fa)")
    ap.add_argument("--min-start", type=int, default=20,
                    help="ignore a dibasic site before this residue; guards against a "
                         "dibasic inside the signal peptide (default: 20). Lower it for a "
                         "projection with no start codon, e.g. exendinY")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    if not os.path.isdir(a.pepdir):
        sys.exit(f"[error] --pepdir is not a directory: {a.pepdir}")
    if a.subdir.strip(os.sep) in ("", ".", ".."):
        sys.exit(f"[error] --subdir must name a new subdirectory, got '{a.subdir}'")
    outdir = os.path.join(a.pepdir, a.subdir)
    if os.path.abspath(outdir) == os.path.abspath(a.pepdir):
        sys.exit("[error] --subdir would write over the input directory")

    paths = sorted(p for p in glob.glob(os.path.join(a.pepdir, a.pattern))
                   if os.path.isfile(p))
    if not paths:
        sys.exit(f"[error] no files match {a.pattern} in {a.pepdir}")

    plan, fails = [], []
    for path in paths:
        recs = read_fasta(path)
        if not recs:
            fails.append(f"{os.path.basename(path)}: no records")
            continue
        if len(recs) > 1:
            fails.append(f"{os.path.basename(path)}: {len(recs)} records, expected 1")
            continue
        name, (head, seq) = next(iter(recs.items()))
        start, end, amid, ev, flags = trim(seq, a.min_start)
        if start is None:
            fails.append(f"{os.path.basename(path)}: {';'.join(flags)}")
            continue
        plan.append(dict(name=name, head=head, file=os.path.basename(path),
                         pre=len(seq), start=start, end=end, amid=amid,
                         ev=ev, flags=flags, mature=seq[start - 1:end]))
    for f in fails:
        print(f"[warn] skipped {f}", file=sys.stderr)
    if not plan:
        sys.exit("[error] no precursor yielded a mature peptide")

    if not a.dry_run:
        os.makedirs(outdir, exist_ok=True)
    man = ["\t".join(["name", "file", "pre_len", "start", "end", "mat_len",
                      "amidated", "c_term_evidence", "flags", "mature"])]
    combined = []
    for p in plan:
        rest = p["head"].split(None, 1)[1] if " " in p["head"] else ""
        head = (f'{p["name"]} {rest} mature:{p["start"]}-{p["end"]}'
                f'{" amidated" if p["amid"] else ""}').replace("  ", " ").strip()
        combined.append((head, p["mature"]))
        dest = os.path.join(outdir, p["file"])
        if os.path.abspath(dest) == os.path.abspath(os.path.join(a.pepdir, p["file"])):
            sys.exit(f'[error] refusing to overwrite input {p["file"]}')
        if not a.dry_run:
            with open(dest, "w") as fh:
                fh.write(f">{head}\n")
                for i in range(0, len(p["mature"]), 60):
                    fh.write(p["mature"][i:i + 60] + "\n")
        man.append("\t".join([p["name"], p["file"], str(p["pre"]), str(p["start"]),
                              str(p["end"]), str(len(p["mature"])),
                              "yes" if p["amid"] else "no", p["ev"],
                              ";".join(p["flags"]) or "-", p["mature"]]))
    if not a.dry_run:
        with open(os.path.join(outdir, "all_mature.fa"), "w") as fh:
            for head, seq in combined:
                fh.write(f">{head}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        with open(os.path.join(outdir, "manifest.tsv"), "w") as fh:
            fh.write("\n".join(man) + "\n")
    print("\n".join(man))
    n_flag = sum(1 for p in plan if p["flags"])
    print(f'[info] {len(plan)} mature peptides, {n_flag} flagged, '
          f'{len(fails)} skipped -> {outdir}{" (dry run)" if a.dry_run else ""}',
          file=sys.stderr)


if __name__ == "__main__":
    main()
