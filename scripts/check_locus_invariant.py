"""P0-1 regression check: every locus record must contain its own reference tract.

`build_hypotheses` holds the flanks fixed and enumerates {base * k} for k around
k_ref = end - start. So a locus record whose `window[start:end] != base * k_ref`
puts the reference *outside* its own hypothesis set: the posterior is then forced
to pick some non-reference tract length and carries large residual mass no matter
how clean the pileup is.

That is exactly what produced the meaningless control row of Table III
(ANALYSIS.md F2): 246/316 control loci malformed, 78% spurious call rate,
rho_control = 0.126 against ~0.002 for the homopolymer classes.

This script exercises `build_loci` end to end on a *synthetic* chromosome --
no network, no real BAM, per CLAUDE.md -- and reports the invariant at two
levels:

  tract level   the Tract objects each finder emits satisfy
                seq[t.start:t.end] == t.base * t.length
  record level  the dicts build_loci hands to rho_experiment.py satisfy
                window[start:end] == base * (end - start)

The record-level check is the assertion inside `build_loci` itself; this script
is how you see it fire. Run it before and after any change to tract discovery.

Writes results/control_invariant.json.
"""
import argparse, importlib.util, json, os, random, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import pysam

from pcana.tracts import find_homopolymers, find_clean_controls


def _load_extract_loci():
    """scripts/03_extract_loci.py is not an importable module name."""
    path = os.path.join(ROOT, "scripts", "03_extract_loci.py")
    spec = importlib.util.spec_from_file_location("_extract_loci", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --------------------------------------------------------------------------
# synthetic chromosome
# --------------------------------------------------------------------------

def high_complexity(n, rng, max_run=3):
    """Random sequence with no run longer than `max_run`. Runs of 2 and 3 occur
    naturally at the rate a uniform base composition implies -- those are what
    the fixed control finder is supposed to anchor on."""
    out = []
    for _ in range(n):
        while True:
            b = rng.choice("ACGT")
            if len(out) >= max_run and all(x == b for x in out[-max_run:]):
                continue
            out.append(b)
            break
    return out


def make_reference(length, rng, tract_every=20000, tract_offset=3137):
    """High-complexity background with isolated long homopolymers punched in.

    Long tracts are deliberately offset from the control stride so the control
    windows land on pure background -- otherwise the finder rejects them and
    there is nothing to check.
    """
    seq = high_complexity(length, rng)
    tracts = []
    pos = tract_offset
    while pos + 64 < length:
        L = rng.randint(8, 20)
        base = rng.choice("ACGT")
        other = [b for b in "ACGT" if b != base]
        # isolate the run so find_homopolymers recovers exactly [pos, pos+L)
        seq[pos - 1] = rng.choice(other)
        seq[pos - 2] = rng.choice([b for b in "ACGT" if b != seq[pos - 1]])
        for i in range(L):
            seq[pos + i] = base
        seq[pos + L] = rng.choice(other)
        seq[pos + L + 1] = rng.choice([b for b in "ACGT" if b != seq[pos + L]])
        tracts.append((pos, pos + L, base))
        pos += tract_every
    return "".join(seq), tracts


def write_fasta(path, chrom, seq, width=60):
    with open(path, "w") as fh:
        fh.write(f">{chrom}\n")
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")
    pysam.faidx(path)


def write_bam(path, chrom, seq, rlen=400, step=40):
    """Perfect-match reads tiling the chromosome at ~10x. Enough for
    read_segments' >= 5 spanning reads; the pileup content is irrelevant here
    because we are checking reference-window construction, not the posterior."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": chrom, "LN": len(seq)}]}
    n = 0
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for pos in range(0, len(seq) - rlen, step):
            a = pysam.AlignedSegment()
            a.query_name = f"r{n}"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigartuples = [(0, rlen)]
            a.query_sequence = seq[pos : pos + rlen]
            a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
            out.write(a)
            n += 1
    pysam.index(path)
    return n


def write_truth(path, chrom, seq, tracts, rng, genuine_every=3):
    """A 1 bp deletion (dl = -1, so dl % 3 != 0) at every `genuine_every`-th
    tract. Those tracts become the `genuine` class; the rest become `artifact`."""
    genuine = tracts[::genuine_every]
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom},length={len(seq)}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for s, e, base in genuine:
            ref = seq[s - 1 : s + 1]          # anchor base + first tract base
            fh.write(f"{chrom}\t{s}\t.\t{ref}\t{ref[0]}\t.\tPASS\t.\n")
    return len(genuine)


def write_mask(path, chrom, seq):
    with open(path, "w") as fh:
        fh.write(f"{chrom}\t0\t{len(seq)}\n")


# --------------------------------------------------------------------------
# the invariant
# --------------------------------------------------------------------------

def survey_tracts(seq, chrom, stride, min_tract):
    """Tract-level invariant, straight off the finders. Needs no BAM, so it
    still reports numbers when build_loci aborts on the record-level assertion."""
    finders = {
        "artifact/genuine": find_homopolymers(seq, chrom, min_len=min_tract),
        "control": find_clean_controls(seq, chrom, stride=stride),
    }
    survey = {}
    for name, tracts in finders.items():
        bad = [t for t in tracts
               if seq[t.start : t.end] != t.base * t.length]
        survey[name] = {
            "n": len(tracts),
            "malformed": len(bad),
            "malformed_frac": round(len(bad) / len(tracts), 4) if tracts else None,
            "examples": [{"key": t.key, "base": t.base, "length": t.length,
                          "seq": seq[t.start : t.end]} for t in bad[:3]],
        }
    return survey


def survey_records(loci):
    """Record-level invariant over what build_loci actually emits."""
    survey = {}
    for cls, recs in loci.items():
        bad = []
        for r in recs:
            k_ref = r["end"] - r["start"]
            if r["window"][r["start"] : r["end"]] != r["base"] * k_ref:
                bad.append(r)
        survey[cls] = {
            "n": len(recs),
            "malformed": len(bad),
            "tract_lengths": sorted({r["end"] - r["start"] for r in recs}),
            "examples": [{"key": r["key"],
                          "observed": r["window"][r["start"] : r["end"]],
                          "expected": r["base"] * (r["end"] - r["start"])}
                         for r in bad[:3]],
        }
    return survey


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--length", type=int, default=400_000)
    p.add_argument("--stride", type=int, default=50_000,
                   help="must match the stride build_loci uses for controls")
    p.add_argument("--flank", type=int, default=25)
    p.add_argument("--min-tract", type=int, default=8)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--json-out",
                   default=os.path.join(ROOT, "results", "control_invariant.json"))
    a = p.parse_args()

    rng = random.Random(a.seed)
    chrom = "chr20t"
    seq, tracts = make_reference(a.length, rng)

    out = {"synthetic": {"chrom": chrom, "length": a.length, "seed": a.seed,
                         "long_tracts": len(tracts), "stride": a.stride,
                         "flank": a.flank, "min_tract": a.min_tract}}

    out["tract_level"] = survey_tracts(seq, chrom, a.stride, a.min_tract)

    print("=== tract-level invariant:  seq[start:end] == base * length ===")
    for name, s in out["tract_level"].items():
        verdict = "ok" if s["malformed"] == 0 else "MALFORMED"
        print(f"  {name:<18} n={s['n']:<5} malformed={s['malformed']:<5} {verdict}")
        for ex in s["examples"]:
            print(f"      {ex['key']}: seq={ex['seq'][:20]!r} "
                  f"but base*length={ex['base'] * min(ex['length'], 20)!r}...")

    with tempfile.TemporaryDirectory() as td:
        fasta = os.path.join(td, "ref.fa")
        bam = os.path.join(td, "reads.bam")
        vcf = os.path.join(td, "truth.vcf")
        bed = os.path.join(td, "mask.bed")
        write_fasta(fasta, chrom, seq)
        n_reads = write_bam(bam, chrom, seq)
        n_genuine = write_truth(vcf, chrom, seq, tracts, rng)
        write_mask(bed, chrom, seq)
        out["synthetic"].update(reads=n_reads, truth_records=n_genuine)

        extract_loci = _load_extract_loci()
        print("\n=== record-level invariant: build_loci assertion ===")
        try:
            loci = extract_loci.build_loci(fasta, bam, vcf, bed, [chrom],
                                           flank=a.flank, min_tract=a.min_tract)
        except AssertionError as exc:
            out["assertion"] = {"fired": True, "message": str(exc)}
            out["status"] = "FAIL"
            print(f"  AssertionError: {exc}")
        else:
            out["record_level"] = survey_records(loci)
            bad = sum(s["malformed"] for s in out["record_level"].values())
            out["assertion"] = {"fired": False, "message": ""}
            out["status"] = "PASS" if bad == 0 else "FAIL"
            for cls, s in out["record_level"].items():
                print(f"  {cls:<10} n={s['n']:<5} malformed={s['malformed']:<5} "
                      f"k_ref={s['tract_lengths']}")

    os.makedirs(os.path.dirname(a.json_out), exist_ok=True)
    with open(a.json_out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nstatus: {out['status']}   ->  {os.path.relpath(a.json_out, ROOT)}")
    return 0 if out["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
