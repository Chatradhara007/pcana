# Analysis — conclusions, observations, and what to change

Companion to [`RUN_REPORT.md`](RUN_REPORT.md), which records *what was run*.
This file records *what it means* and *what to do next*.

Everything below is derived from the artifacts in `results/` produced by the
run described in `RUN_REPORT.md`: 500 artifact / 500 genuine / 316 control loci
from HG002 chr20, 60× ONT R10.4.1 SUP, GIAB v4.2.1 truth with the
high-confidence mask applied, analysed under E0/E1/E2.

The reproduction script for every number in this file is
[`scripts/analysis_checks.py`](scripts/analysis_checks.py).

---

## 1. Headline

The pipeline runs end to end on real data and produces a Table III. As
literally reported, that table says **falsification criterion 1 fails**: median
ρ is 0.0017 at homopolymer artifacts versus 0.0048 at genuine frameshifts, so
the difference has the wrong sign (p = 0.24).

**That verdict is confounded and should not be reported as-is.** Two defects in
how the comparison is constructed account for it, and both are fixable inside
this repo. After correcting the first, the effect changes sign to the predicted
direction — consistently, across all three error models — but remains far too
small to matter for the paper's downstream claim.

The honest one-line summary is not "the precondition fails." It is:

> The precondition points the right way once the classes are matched on tract
> length, but the effect is ~0.007 in ρ, roughly two orders of magnitude below
> what would reorder neoantigen candidates. The mechanism is real; the
> magnitude is not actionable.

That is a stronger and more defensible result than either the raw "fails"
verdict or an uncorrected positive one, and it is publishable.

---

## 2. Findings

### F1 — The artifact/genuine comparison is confounded by tract length

The two classes are not matched on the variable that most strongly drives ρ.

| | median tract length | range |
|---|---|---|
| Artifact | 10 bp | 8–20 |
| Genuine | 13 bp | 8–25 |

And ρ rises steeply with tract length (E2, artifact class): 0.0011 at 8–9 bp →
0.0158 at 12–14 bp → 0.0395 at 18+ bp. Genuine loci are systematically longer,
so they inherit higher ρ *by composition alone*, independent of whether they are
genuine.

Matching artifact loci 1:1 to genuine loci of identical tract length and
re-running a paired sign-flip permutation test reverses the result:

| Model | unmatched diff | matched diff (median of 60 draws) | 5–95% over draws | sign > 0 | matched p |
|---|---|---|---|---|---|
| E0 | +0.0017 (p=0.73) | **+0.0041** | [+0.0025, +0.0043] | 60/60 | 0.26 |
| E1 | +0.0001 (p=0.80) | **+0.0009** | [+0.0006, +0.0011] | 60/60 | 0.12 |
| E2 | −0.0031 (p=0.24) | **+0.0074** | [+0.0054, +0.0078] | 60/60 | 0.056 |

The sign is positive in **all 60 matching draws for all three models** — that
part is robust. Significance is not: E2 reaches p < 0.05 in 43% of draws and has
median p = 0.056. Artifact ρ exceeds genuine ρ in only ~56% of matched pairs,
barely above a coin flip.

So: the direction the paper predicts is real and reproducible. Its magnitude is
0.001–0.007. Do not over-claim from the matched analysis — a single favourable
matching draw yields p = 0.025, and quoting that number alone would be a
selection artifact.

### F2 — The control class is malformed, and its row of Table III is meaningless

This is a bug in `03_extract_loci.py`, not a property of the data.

Control loci are built by taking the midpoint of a high-complexity 60 bp window
and declaring `seq[s0:s0+2]` to be a "tract" of `base = seq[s0]` with
`truth_k = 2`. But in a high-complexity window those two bases are, by
construction, usually *different*. The hypothesis set built by
`build_hypotheses` is then `{base×1 … base×5}` — and the true reference
sequence is not in it.

**246 of 316 control loci (78%) have `window[start:end] != base × (end−start)`.**
The homopolymer classes are clean: 0/500 malformed in both artifact and genuine.

The consequences are visible throughout the results and all point the same way:

- 234/300 control loci (78%) produce a "non-reference call" — matching the 78%
  malformed rate almost exactly. Clean high-complexity regions with no truth
  variant should essentially never call.
- ρ_control = 0.126, an order of magnitude *above* both homopolymer classes.
- The control ρ distribution piles up at a ceiling: 10% of control loci sit at
  exactly 0.1803, and the top quartile is within 0.002 of it.

`GUIDE.md` §3 says a high control row means "ρ isn't measuring homopolymer
ambiguity — it's measuring something generic … and the comparison is invalid."
That instinct is right, but the cause here is not coverage. It is a
misspecified hypothesis set: the posterior is forced to choose among five
hypotheses none of which is the reference, so it calls something non-reference
and carries large residual mass.

**This was confirmed directly.** Re-running step 4 on the 70 well-formed
control loci only (`results/table3_validctl.json`, filter:
`window[start:end] == base × k_ref`):

| control set | n | spurious call rate | median ρ |
|---|---|---|---|
| all controls, as shipped | 316 | **234/300 (78%)** | 0.1263 |
| well-formed controls only | 70 | **0/70 (0%)** | n/a — no calls to summarise |

Zero false calls at correctly-constructed controls, against 78% at malformed
ones. The control row of Table III was an artifact of hypothesis construction
end to end; there is no residual "generic uncertainty" effect underneath it.
The artifact and genuine rows are byte-identical between the two runs, so the
defect is confined to the control class.

That is the cleanest result of the whole exercise, and it is good news: once
fixed, the control does exactly what a control should. **It does not invalidate
F1** — the artifact and genuine classes are constructed correctly (0/500
malformed each).

### F3 — ρ is strongly bimodal, and the median is the wrong summary statistic

Table III reports medians. The distribution is not unimodal, so the median
discards the part of the data that matters most (E2, artifact class):

| statistic | value |
|---|---|
| median | 0.0017 |
| mean | 0.0882 |
| fraction with ρ < 0.001 | 47.2% |
| fraction with ρ > 0.05 | 29.6% |
| fraction with ρ > 0.1 | 24.8% |
| 90th percentile | 0.385 |
| max | 0.646 |

Roughly half of homopolymer loci are *fully resolved* by 50× SUP reads, and a
quarter carry substantial residual mass. Genuine loci behave the same way
(median 0.0048, mean 0.0855, 24.4% above 0.1).

This matters directly for the paper's conclusion. Proposition 2's reorderable
window is 2·ρ, and it is evaluated per candidate pair, not at the median:

| Model | window from median ρ | window from mean ρ |
|---|---|---|
| E0 | 0.013 | 0.190 |
| E1 | 0.002 | 0.128 |
| E2 | 0.007 | 0.174 |

A 25× spread. The median-based number says the method provably cannot act; the
mean-based number is within range of real presentation-score gaps. The truthful
statement is neither: **the method cannot act at ~half of homopolymer loci and
could plausibly act at ~a quarter of them**, and the paper should report the
fraction of loci above an actionability threshold rather than a median.

### F4 — The error model shifts ρ's level but largely preserves its ranking

Falsification criterion 3 asks whether context-aware error modelling matters.

- Per-locus rank correlation between models (550 loci called by all three):
  E0–E1 0.87, E1–E2 0.81, E0–E2 0.72.
- Pearson correlation is much lower (0.52 / 0.45 / 0.37), i.e. the *values*
  move a lot even where the *ordering* is stable.
- No model rescues the unmatched precondition; all three fail it.
- After matching (F1), all three give the predicted sign.

Interpretation: which loci are ambiguous is a fairly robust, model-independent
property of the pileup; how much ambiguity is assigned is not. A learned
emission model (E3) would therefore be calibrating a quantity whose ordering is
already largely determined — which caps how much it can contribute, and is
directly relevant to whether the transformer earns its place in the paper.

One caveat on the ablation table: E0 called only 52/300 control loci versus 234
for E1 and E2, so E0's control row is a much smaller and differently-selected
sample. Do not compare control rows across models.

### F5 — Coverage is saturated; this experiment cannot titrate it

Within the depth range actually present (35–60× after filtering), ρ shows no
usable trend: artifact median ρ is 0.0008 at 30–49× and 0.0023 at 50–60×.
Validation check C3 shows ρ falling with coverage on synthetic data, but only
across 2–40×. The real data never gets low enough to see it.

The coverage titration listed in the paper's TODOs cannot be answered by
subsetting this BAM at the top end. It needs deliberate downsampling to
5/10/15/20×, which is cheap and is not currently in the pipeline.

### F6 — The locus sample is a contiguous prefix of the chromosome, not a sample of it

`build_loci` iterates in genomic order and stops at `max_loci_per_class = 500`.
The resulting spans on a 64.4 Mb chromosome:

| class | chr20 span | fraction of chromosome |
|---|---|---|
| artifact | 82,334 – 1,483,108 | 2.2% |
| genuine | 92,969 – 5,666,657 | 8.6% |
| control | 300,000 – 64,000,000 | ~99% |

Artifact and genuine loci are drawn from *different, non-overlapping-in-extent*
regions of the p-arm subtelomere. Any regional variation in GC content, repeat
density, mappability, or coverage is therefore confounded with class label, on
top of the tract-length confound in F1. Controls, which use a fixed stride, are
the only class sampled across the whole chromosome — which is itself an
inconsistency.

### F7 — The homopolymer classes are heavily A/T-skewed

Artifact: 263 T, 226 A, 7 C, 4 G. Genuine: 247 T, 237 A, 10 G, 6 C. Long
homopolymers in the human genome are overwhelmingly A/T, so this is expected
biology rather than a bug — but it means the result speaks to poly-A/T tracts
essentially only, and G/C homopolymers (which have different ONT error
signatures) are untested. Say so rather than letting a reader assume coverage
of all four bases.

---

## 3. Threats to validity that the run cannot address

These are limits of the experiment as designed, not defects to fix in code.

1. **One chromosome, one sample, one basecaller.** chr20 of HG002, dorado SUP,
   R10.4.1. No claim about other chemistries, other samples, or older
   basecallers is supported.
2. **HG002 is germline.** `GUIDE.md` argues correctly that Remark 4 permits
   this for an alignment-level measurement, and Table III is alignment-level.
   But the "genuine frameshift" class here is common germline indels, which are
   typically at VAF 0.5 or 1.0. A subclonal somatic frameshift at VAF 0.1 is a
   different — and much harder — inference problem, and it is the one the paper
   ultimately cares about. The experiment is a *lower bound* on difficulty.
3. **The artifact class is presumptive.** "Homopolymer ≥ 8 bp, inside the
   high-confidence mask, no GIAB variant within ±10 bp, but the pileup calls
   non-reference." The mask makes this much better than nothing, but GIAB v4.2.1
   is itself partly short-read-derived and is known to be weakest precisely at
   long homopolymers. Some fraction of the "artifact" class is real variation
   GIAB missed. This biases toward the null.
4. **The "genuine" class is defined by an arithmetic proxy.** `dl % 3 != 0`
   where `dl = len(alt) − len(ref)`, with no reading-frame or coding-context
   check. A length-1 indel in an intron counts as a "frameshift." For a
   Stage 2 alignment-level measurement that is defensible; for anything
   peptide-facing it is not.
5. **83% of artifact loci produced a non-reference call** (250/300). For 50×
   SUP data that is implausibly high as a false-positive rate, and it is a
   second reason to suspect class contamination per point 3 above.

---

## 4. What to change, in priority order

### P0 — Correctness. Nothing should be published before these.

1. **Fix control locus construction** (`03_extract_loci.py`, `find_clean_controls`).
   A control should be a genuine short homopolymer (2–3 bp) inside a
   high-complexity window, so that `window[start:end] == base × k_ref` holds and
   the reference is a member of the hypothesis set. Add an assertion to that
   effect in `build_loci` for *every* class; it would have caught this at the
   first run. Until then, drop the control row rather than report it. Confirmed
   fixable: well-formed controls give a 0% spurious call rate (F2).

2. **Stratify or match the criterion-1 test on tract length** (`04_analyze_loci.py`).
   The unmatched comparison in the current script is confounded (F1). Report the
   matched estimate with its across-draw spread, or fit ρ ~ class + tract_length
   and report the class coefficient. Do not report a single matching draw.

3. **Sample loci randomly across the chromosome, not by genomic prefix.**
   Reservoir-sample to `max_loci_per_class` over the full scan instead of
   breaking early (F6). Same fix makes all three classes consistent.

### P1 — Statistics and reporting

4. **Stop leading with the median.** Report the full ρ distribution and an
   explicit actionability fraction — e.g. "fraction of loci with ρ > 0.05" —
   alongside it (F3). This is the number Proposition 2 actually needs and it is
   currently absent from Table III.

5. **Report ρ per tract-length bin.** The tract-length trend is the paper's
   actual mechanistic claim and it *is* visible in the data; the marginal median
   hides it. This also makes the figure and the table say the same thing.

6. **Match classes on depth as well as tract length**, or include depth as a
   covariate. Median depths are close (54 vs 52) so this is unlikely to change
   anything, but it should be shown rather than assumed.

7. **Add a negative control that must fail.** Permute class labels and confirm
   the pipeline reports no effect. Cheap, and it is the check that would have
   flagged F2 as a construction artifact rather than a finding.

### P2 — Scope, to make the result generalisable

8. **Run more than one chromosome.** `scripts/download_data.sh` is already
   parameterised by `CHROM`; chr1, chr20, chrX gives size, GC, and ploidy
   variation for one extra download each.

9. **Add explicit coverage downsampling** (5/10/15/20/30/40×) from the existing
   BAM. This answers the coverage titration TODO properly (F5) and costs no new
   data.

10. **Add a somatic sample at Stage 3.** HCC1395/SEQC2, as both `README.md` and
    `GUIDE.md` already recommend — it has somatic small-variant truth, which
    COLO829 does not.

11. **Report G/C homopolymers separately** or state the A/T restriction (F7).

### P3 — Engineering

12. **Performance.** ~3 s per locus, ~35 min per model per 900 loci, single
    core. `locus_posterior` runs `n_reads × n_hypotheses` independent forward
    passes with no parallelism. A `multiprocessing.Pool` over loci is a
    ~10-line change for a 4–8× speedup and would make the P2 sweeps practical.

13. **Cache the forward matrix across error models.** E0/E1/E2 differ only in
    emissions, but each re-runs every pair-HMM pass from scratch. The ablation
    currently costs 3× a single run.

14. **The progress print in `04_analyze_loci.py` sits after the
    `--require-call` `continue`**, so on real data it emits almost nothing for
    long stretches. Move it above the filter.

15. **Pin dependency versions.** `requirements.txt` uses floors only; this run
    resolved to numpy 2.4.6 / scipy 1.17.1 / pysam 0.24.0. A reproducibility
    statement needs a lockfile.

16. **`load_truth` parses all 4.1M genome-wide VCF records** to use one
    chromosome. Filter by `--chroms` at the `fetch` level — the `.tbi` is
    already downloaded.

---

## 5. Recommended framing for the paper

The result supports a narrower claim than the draft makes, and it supports that
claim well:

> On 60× ONT R10.4.1 SUP reads, alignment ambiguity at long homopolymers is
> real, is concentrated in a minority of loci (~25% carry ρ > 0.1), and rises
> with tract length as predicted. But after controlling for tract length,
> ambiguity at spurious homopolymer calls exceeds that at genuine frameshifts by
> only ~0.007 in ρ — a Proposition 2 reordering window of ~0.015, well below the
> spread of real presentation scores. Alignment-posterior marginalisation is
> therefore measurable but not actionable at this coverage and chemistry.

This keeps the mechanism, keeps Propositions 1–3, promotes Limitation 1 to the
abstract, and reports a pre-registered falsification honestly — which
`README.md` §"Preliminary synthetic result" and Section VI-E already commit to.

Section III's redefinition of ρ over path equivalence classes (README, "Two
things to change in the paper") is vindicated by this run: ρ is finite,
well-behaved, and discriminative in the predicted direction. The original
path-level definition would have produced ρ ≈ 1 everywhere and none of the above
would have been visible.

## 6. Minimum work to make this a defensible paper

In dependency order:

1. P0.1, P0.2, P0.3 — the three correctness fixes. Roughly a day.
2. Re-run the full pipeline on chr20. One afternoon with P3.12 applied.
3. P1.4 and P1.5 — reframe Table III around the distribution and the
   tract-length trend rather than three medians.
4. P2.8 and P2.9 — three chromosomes and a coverage titration. This is what
   turns a single-chromosome observation into a result.
5. Rewrite Section VII around the framing in §5.

Steps 1–3 are prerequisites for any submission. Steps 4–5 are what make it a
paper rather than a technical report.
