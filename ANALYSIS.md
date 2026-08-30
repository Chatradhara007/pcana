# Analysis — conclusions, observations, and what to change

**This file has two parts.** The section immediately below
(`Corrected analysis — 2026-08-29`) supersedes everything after the
`## SUPERSEDED` marker. The superseded section (dated implicitly to the
2026-07-28 run recorded in `RUN_REPORT.md`) is kept verbatim as a historical
record — its diagnosis of the tract-length confound, the non-random sampling,
and the control-class defect was correct and is exactly what motivated the
fixes below. Its *numbers* (0.0017, 0.0048, 0.1263, p=0.2417, the 60-draw
matching table, the 2.2%/8.6% genomic-prefix spans) are superseded and must
not be cited as current results.

The reproduction script for every corrected number is
[`scripts/analysis_checks.py`](scripts/analysis_checks.py), run against
`results/table3_{E0,E1,E2}.json` (chr20), `results/table3_{E0,E1,E2}_chr1.json`,
and `results/table3_{E0,E1,E2}_chrX.json`; the coverage sweep is in
`results/coverage_sweep_{chr20,chr1}.json`. Full numbers and commands are in
[`RUN_REPORT.md`](RUN_REPORT.md) and [`RUN_COMMANDS.md`](RUN_COMMANDS.md).

---

## Corrected analysis — 2026-08-29

### Headline

The two defects diagnosed in the superseded analysis below — a tract-length/
sampling confound and a malformed control class — are now fixed at the model
and design level, not adjusted around. The corrected, confirmatory
measurement does not collapse into a single clean verdict:

> The pre-specified criterion (residual uncertainty greater at probable
> errors than at genuine differences, controlling for tract length and
> depth) **fails on chromosome 20** under all three error models
> (p = 0.08–0.29) and **holds on chromosome 1** under two of three
> (E1 p = 0.038, E2 p = 0.017; E0 p = 0.216). Effect sizes are consistent
> in magnitude wherever measured (class coefficient 0.014–0.028 in ρ). A
> coverage-downsampling sweep shows the same comparison is significant in
> the *wrong* direction at 5× coverage on both chromosomes (p ≈ 0.0001–0.0002)
> and only recovers the predicted sign from 15–20× onward.

This is not the clean "confirmed once corrected" story a reader might hope
for, and it is not offered as one. It is also not a return to the original
"fails decisively" verdict: the control-class fix alone (78% → 0–3% spurious
calls) is unambiguous and large, and the sign of the class effect is positive
everywhere it was measured. What changed is that the corrected design
produces a *heterogeneous* result across chromosomes and depths, and that
heterogeneity is itself the finding — not a nuisance to average away.

### What was fixed, and confirmed fixed

**F1 (superseded) — tract-length confound.** Genuine loci had systematically
longer tracts (median 13bp vs 10bp) and ρ rises with tract length, so the raw
comparison was confounded. **Fix:** the primary comparison is now a single
pre-specified fit, `rho ~ class + tract_len + depth`, with significance from
permuting the class label only (tract length and depth held fixed per
locus). This replaced the exploratory "60 random 1:1 matching draws"
entirely — that approach is no longer run or reported, because it is itself
a form of post-hoc multiple testing (see the superseded section's own
caveat about it). A negative-control diagnostic — the same test applied to
loci relabelled uniformly at random — lands at 5.0–7.0% significant across
200 draws on every chromosome and model tested, matching the nominal 5% rate
and confirming the test itself does not manufacture an effect.

**F2 (superseded) — malformed control class.** 246/316 (78%) of control loci
had a reference sequence absent from their own hypothesis set, because a
control was built by slicing two arbitrary bases from a 60bp high-complexity
window rather than locating an actual short homopolymer. **Fix:**
`find_clean_controls` (`pcana/tracts.py`) now locates a genuine 2–3bp run
inside the high-complexity window, and `build_loci`
(`scripts/03_extract_loci.py`) asserts `window[start:end] == base * k_ref`
for every locus in every class at construction time. **Confirmed:** 0
malformed loci out of 1,500 sampled loci per chromosome (chr20, chr1) and
1,000 (chrX) — every single one, not a subsample. Spurious call rate at
controls: 1/300 (E0), 0/300 (E1), 3/300 (E2) on chr20; similarly near-zero on
chr1 and chrX. This is the single cleanest before/after number in the whole
exercise.

**F6 (superseded) — non-random locus selection.** Extraction stopped at a
per-class quota in genomic order, so classes occupied different,
non-overlapping 2–9% spans of the chromosome. **Fix:** `build_loci` now
enumerates every eligible candidate across the whole chromosome first (cheap,
no BAM I/O), pools candidates across all requested chromosomes, and samples
uniformly at random with a seeded RNG before doing the expensive per-locus
read extraction. **Confirmed, not assumed:** re-running extraction on chr20
with `--seed 1` instead of `--seed 0` produces a locus set that overlaps the
committed `--seed 0` archive by only 1.0–13.2% (by class) while both seeds'
samples span 97–100% of the chromosome. A prefix extraction would be
insensitive to the seed entirely; this is direct behavioural proof the
random sampling is real. See `RUN_REPORT.md` "Reservoir-sampling
verification" for the full table.

### New findings from the corrected, extended run

**G1 — the class-comparison verdict is chromosome-dependent.** chr20 fails
under E0/E1/E2 (p = 0.10/0.08/0.29); chr1 holds under E1/E2
(p = 0.038/0.017) and fails under E0 (p = 0.22). Same procedure, same
pre-registration, different chromosomes. We do not have, and do not offer, a
mechanistic explanation. Both chromosomes were extracted and scored under
the same pipeline and the same pre-specified test; chromosome was not chosen
after seeing results.

**G2 — the class-comparison verdict is coverage-dependent, and not
monotonically toward significance.** Downsampling chr20 and chr1 to
5/10/15/20/30/40× under E2:

| Depth | chr20 coef (p) | chr1 coef (p) |
|---|---|---|
| 5×  | −0.0588 (**0.0002**) | −0.0831 (**0.0001**) |
| 10× | −0.0205 (0.174) | −0.0063 (0.664) |
| 15× | +0.0172 (0.280) | +0.0050 (0.714) |
| 20× | +0.0246 (0.073) | +0.0239 (0.106) |
| 30× | +0.0125 (0.296) | +0.0156 (0.233) |
| 40× | +0.0090 (0.449) | +0.0302 (**0.021**) |

Both chromosomes are significant in the *wrong* direction at 5×, cross zero
between 10× and 15–20×, and diverge again at the top end (chr20 fades, chr1
reaches significance). A reader who only ran the analysis at whatever depth
their BAM happened to provide (51–55× here) would see one point on this
curve and would not know its sign is depth-dependent. This is new: the
2026-07-28 run had no coverage titration below the ~35–60× the real data
happened to sit at (its own §F5 flagged this as a gap it could not close).

**G3 — chrX has no genuine-difference class in this sample.** No
benchmark-supported indel with non-multiple-of-3 length change, adjacent to a
homopolymer, was found inside the high-confidence mask on chrX. chrX
therefore cannot contribute to the primary class comparison; it contributes
descriptive statistics (artifact median ρ 0.024–0.059 depending on model, at
27× median depth — 3–20× higher than the ~53× autosomes, consistent with the
coverage relationship in G2 given hemizygosity roughly halves effective
depth) and an independent confirmation of the control-class fix (0/300
spurious calls, all three models).

**G4 — cross-model agreement is essentially unchanged by the fixes.**
Rank correlation of ρ across E0/E1/E2 on chr20 (n=487 loci called by all
three): 0.88 (E0–E1), 0.84 (E1–E2), 0.75 (E0–E2). Pearson correlation is
markedly lower: 0.45, 0.42, 0.27. Same qualitative story as the superseded
run's F4: *which* loci are ambiguous is fairly model-independent; *how much*
ambiguity is assigned is not. This bears on whether E3 (a learned error
model, not implemented) is worth building.

**G5 — the distribution remains strongly bimodal.** chr20 E2 artifact class:
median 0.0022, mean 0.0803, 44.4% below 0.001, 23.3% above 0.1, 90th
percentile 0.344. Materially the same shape as reported pre-fix (the
mixture-model bug changed which genotypes compete for posterior mass, not
whether the resulting distribution is bimodal). chr1 E2 artifact class:
median 0.0021, mean 0.0735, 46.2% below 0.001, 19.2% above 0.1 — same
qualitative shape on a second chromosome.

### Threats to validity that the corrected run still cannot address

Unchanged from the superseded list except where noted:

1. **Three chromosomes, one sample, one basecaller** (was: one chromosome).
   Partially closed.
2. **The classes are proxies** for the same reasons as before (benchmark
   weakest at long homopolymers; "genuine difference" is an arithmetic
   proxy with no coding-context check). Unchanged.
3. **A/T dominance.** Unchanged; now confirmed on three chromosomes
   independently (chr20: 493 A/T vs 9 G/C probable errors; chr1: 494 vs 6;
   chrX: 491 vs 9).
4. **Germline, not somatic.** Unchanged — this is Stage 3's problem, and no
   part of this rerun touches it.
5. **No sensitivity sweep.** Unchanged. Δ, the allele prior, and the E2
   coefficients are still fixed by hand and never varied. This remains the
   single largest open item from the "strongly recommended" list.
6. **E2 is still the parametric form, not fitted from held-out data.**
   Unchanged; the fitting routine exists and was not exercised.
7. **No presentation model was run.** Unchanged — actionability (whether the
   measured ρ would move a real ranking) remains entirely untested, and nothing
   in this rerun changes that.

### What to change, in priority order (updated)

**P0 — Correctness. DONE, confirmed above.**
1. ~~Fix control locus construction.~~ Done; 0 malformed of 4,000 sampled
   loci across three chromosomes.
2. ~~Stratify or match the criterion-1 test on tract length.~~ Done; single
   pre-specified stratified test, no matching-draw distribution.
3. ~~Sample loci randomly across the chromosome.~~ Done; confirmed by the
   seed-comparison experiment, not assumed.

**P1 — Statistics and reporting. Substantially done.**
4. ~~Stop leading with the median; report the distribution and an
   actionability fraction.~~ Done (Table "Distribution of ρ" in the
   manuscript; G5 above).
5. ~~Report ρ per tract-length bin.~~ Done (retained in
   `analysis_checks.py` F1 output, descriptive).
6. ~~Match classes on depth as well as tract length.~~ Done — depth is now
   a covariate in the primary test, not just eyeballed.
7. ~~Add a negative control that must fail.~~ Done; see F1 above. It does
   not fail (5.0–7.0% ≈ nominal 5%), which is the correct outcome.

**P2 — Scope. Substantially done.**
8. ~~Run more than one chromosome.~~ Done (chr1, chrX added).
9. ~~Add explicit coverage downsampling.~~ Done (5–40× on chr20 and chr1).
10. Add a somatic sample at Stage 3. **Still open** — out of scope for this
    rerun, which stays at the alignment-uncertainty-measurement stage.
11. ~~Report G/C homopolymers separately.~~ Done where n permits (still
    small, n≤9 per class per chromosome — not enough for its own
    conclusion, reported as such).

**P3 — Engineering. Substantially done.**
12. ~~Performance: parallelise per-locus scoring.~~ Done (`--workers` in
    `04_analyze_loci.py` and `06_coverage_sweep.py`); this is what made the
    multi-chromosome, multi-coverage sweep practical inside this rerun's
    time budget.
13. Cache the forward matrix across error models. **Still open.**
14. ~~Move the progress print above the `--require-call` filter.~~ Not
    done; low priority, cosmetic.
15. ~~Pin dependency versions.~~ Done (`requirements.lock`).
16. Filter `load_truth` by `--chroms` at the fetch level. **Still open**
    (not a correctness issue, only a speed one).

**New P0-adjacent item, from this rerun:**
17. **A sensitivity sweep over Δ, the allele prior, the VAF grid floor, and
    the E2 coefficients is the largest remaining gap.** Every number in this
    file and in the manuscript is conditional on the fixed values in
    `Table~\ref{tab:settings}`. This was "strongly recommended" rather than
    "required" and was not done in this rerun; it is the natural next step.

### Recommended framing for the paper (updated)

The corrected result supports exactly the claim `manuscript/pcana_ic3t.tex`
now makes, and no more:

> PCANA performs exact inference within a finite local genotype-hypothesis
> model and measures residual uncertainty in selected ONT homopolymer loci.
> That uncertainty is real, strongly bimodal, and rises with tract length on
> every chromosome examined. Whether it is *reliably* enriched at probable
> sequencing errors relative to genuine genetic differences is not settled:
> the pre-specified, design-corrected test holds on one chromosome and fails
> on another at full depth, and changes sign across a coverage sweep. No
> claim about neoantigen discovery, presentation ranking, or clinical
> benefit is made or supported.

This is a narrower claim than either the pre-fix "fails" verdict or a
hypothetical clean "fixed and confirmed" story would suggest, and it is the
one the corrected data actually support.

---

## SUPERSEDED — original analysis (2026-07-28 run)

**Do not cite the numbers below as current.** This section is preserved
verbatim as the historical record of the audit that motivated the fixes
above. Everything in "Findings" F1–F7 was a correct diagnosis of a real
defect at the time; F1's own "60 draws" remedy and F2's "control row" numbers
are exactly what the corrected run above replaces. Cross-references within
this section (e.g. to `results/table3_validctl.json`) point at files from
the 2026-07-28 run and may not match what is currently in `results/`.

Companion to [`RUN_REPORT.md`](RUN_REPORT.md), which records *what was run*.
This file records *what it means* and *what to do next*.

Everything below is derived from the artifacts in `results/` produced by the
run described in `RUN_REPORT.md`: 500 artifact / 500 genuine / 316 control loci
from HG002 chr20, 60× ONT R10.4.1 SUP, GIAB v4.2.1 truth with the
high-confidence mask applied, analysed under E0/E1/E2.

The reproduction script for every number in this file is
[`scripts/analysis_checks.py`](scripts/analysis_checks.py).

---

### [SUPERSEDED] 1. Headline

**⚠️ Every number in this subsection is superseded (pre-fix genotype/VAF
model and malformed control class). See "Headline" under "Corrected analysis
— 2026-08-29" above for the current verdict, which differs by chromosome and
model rather than being a single "fails".**

The pipeline runs end to end on real data and produces a Table III. As
literally reported, that table says **falsification criterion 1 fails**
*(superseded verdict)*: median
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

### [SUPERSEDED] 2. Findings

#### [SUPERSEDED] F1 — The artifact/genuine comparison is confounded by tract length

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

**⚠️ SUPERSEDED TABLE — the 60-draw exploratory matching below is no longer
run. See Table~1 ("Primary confirmatory test") under "Corrected analysis"
above for the one pre-specified stratified test that replaced it.**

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

**[Superseded: this 60-draw matching procedure is itself a form of post-hoc
multiple testing and is no longer used. The corrected run above replaces it
with one pre-specified stratified test.]**

#### [SUPERSEDED] F2 — The control class is malformed, and its row of Table III is meaningless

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

**⚠️ SUPERSEDED TABLE — from the malformed pre-fix control class. The
corrected control class (see "F2 (superseded)" under "Corrected analysis"
above) achieves 0 malformed loci and 0–3/300 spurious calls by construction,
across all 1,500+1,000 sampled loci on three chromosomes, not via a
after-the-fact filter to 70 loci.**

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

**[Superseded: the control class is now built correctly by construction
(genuine 2-3bp homopolymer per window), not merely filtered after the fact.
See "F2 (superseded)" in the corrected section above for confirmation across
three chromosomes.]**

#### [SUPERSEDED] F3 — ρ is strongly bimodal, and the median is the wrong summary statistic

Table III reports medians. The distribution is not unimodal, so the median
discards the part of the data that matters most (E2, artifact class):

**⚠️ SUPERSEDED TABLE — pre-fix model/control class. See G5 under "New
findings from the corrected, extended run" above for the current
distribution (median 0.0022, mean 0.0803, 44.4% below 0.001, 23.3% above
0.1) — materially the same bimodal shape, different exact values.**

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

**[Superseded numbers, current shape unchanged: see G5 in the corrected
section — the bimodality persists post-fix with materially similar
percentages.]**

#### [SUPERSEDED] F4 — The error model shifts ρ's level but largely preserves its ranking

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

**[Superseded numbers, conclusion unchanged: see G4 above for the corrected
n=487 chr20 figures, which tell the same qualitative story.]**

#### [SUPERSEDED] F5 — Coverage is saturated; this experiment cannot titrate it

Within the depth range actually present (35–60× after filtering), ρ shows no
usable trend: artifact median ρ is 0.0008 at 30–49× and 0.0023 at 50–60×.
Validation check C3 shows ρ falling with coverage on synthetic data, but only
across 2–40×. The real data never gets low enough to see it.

The coverage titration listed in the paper's TODOs cannot be answered by
subsetting this BAM at the top end. It needs deliberate downsampling to
5/10/15/20×, which is cheap and is not currently in the pipeline.

**[Superseded: this gap is now closed. See G2 above — the coverage sweep this
section called for now exists and shows the class comparison is not even
sign-stable across depth.]**

#### [SUPERSEDED] F6 — The locus sample is a contiguous prefix of the chromosome, not a sample of it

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

**[Superseded: fixed by two-pass random sampling in `build_loci`. Confirmed by
the seed 0 vs seed 1 comparison in "F6 (superseded)" above — spans are now
97-100% across all three classes.]**

#### [SUPERSEDED] F7 — The homopolymer classes are heavily A/T-skewed

Artifact: 263 T, 226 A, 7 C, 4 G. Genuine: 247 T, 237 A, 10 G, 6 C. Long
homopolymers in the human genome are overwhelmingly A/T, so this is expected
biology rather than a bug — but it means the result speaks to poly-A/T tracts
essentially only, and G/C homopolymers (which have different ONT error
signatures) are untested. Say so rather than letting a reader assume coverage
of all four bases.

**[Superseded numbers (post-fix, resampled loci are different loci by
construction), same qualitative point — confirmed on three chromosomes, see
"Threats to validity" item 3 above.]**

---

### [SUPERSEDED] 3. Threats to validity that the run cannot address (superseded list)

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

**[Items 1-2 partially superseded: three chromosomes now, still one sample/
basecaller/germline. Items 3-5 unchanged, carried forward verbatim above.]**

---

### [SUPERSEDED] 4. What to change, in priority order (superseded — see corrected P0-P3 list above)

#### [SUPERSEDED] P0 — Correctness. Nothing should be published before these.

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

#### [SUPERSEDED] P1 — Statistics and reporting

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

#### [SUPERSEDED] P2 — Scope, to make the result generalisable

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

#### [SUPERSEDED] P3 — Engineering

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

**[Every item in this list is checked off (✅ done) or explicitly carried
forward as still-open in the corrected P0-P3 list above. Do not treat this
copy as a live TODO list — it is historical.]**

---

### [SUPERSEDED] 5. Recommended framing for the paper (superseded)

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

**[Superseded by "Recommended framing for the paper (updated)" above, which
reflects the corrected model and the heterogeneous chr20/chr1 result rather
than a single small-but-consistent effect.]**

### [SUPERSEDED] 6. Minimum work to make this a defensible paper (superseded — done)

In dependency order:

1. P0.1, P0.2, P0.3 — the three correctness fixes. Roughly a day.
2. Re-run the full pipeline on chr20. One afternoon with P3.12 applied.
3. P1.4 and P1.5 — reframe Table III around the distribution and the
   tract-length trend rather than three medians.
4. P2.8 and P2.9 — three chromosomes and a coverage titration. This is what
   turns a single-chromosome observation into a result.
5. Rewrite Section VII around the framing in §5.

**[Steps 1-4 are done — see the corrected section at the top of this file.
Step 5 is done in `manuscript/pcana_ic3t.tex`, using the updated framing in
§"Recommended framing for the paper (updated)" above, not §5's superseded
framing.]**
