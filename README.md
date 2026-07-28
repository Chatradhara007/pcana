# PCANA — Stage 2 reference implementation

Does alignment uncertainty at long homopolymers actually exist in the quantity
the method needs? This repo answers that question, and nothing else.

It implements the single experiment the paper itself flags as decisive
(Table III note: *"the most informative experiment in the paper and should be
run first. If it fails, the remaining experiments are unnecessary"*).

**New here? Read [`GUIDE.md`](GUIDE.md)** — plain language, plus the exact
download URLs and commands for a real run.

---

## Quick start

```bash
git clone <your-repo-url> && cd pcana
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
./run_all.sh                    # ~4 min, no downloads needed
```

---

## Run the scripts in this order

Numbered on disk so the order is unambiguous.

| # | Script | Needs | Time | What it answers |
|---|---|---|---|---|
| **0** | `scripts/00_validate.py` | nothing | ~1 min | Is the implementation correct? 6 checks, each tied to a claim in the paper. **Never skip this.** |
| **1** | `scripts/01_demo_synthetic.py` | nothing | ~1 min | What does Table III look like? Fake data, so you can debug the output format before wrestling with a 100 GB BAM. |
| **2** | `scripts/02_regime_sweep.py` | nothing | ~2 min | At what coverage and tumour purity could this method act *at all*? Maps where ρ is non-zero. |
| **3** | `scripts/03_extract_loci.py` | BAM, reference, truth VCF, **high-confidence BED** | 20–60 min | Pulls real homopolymer loci and their read pileups out of a BAM → `loci.npz` |
| **4** | `scripts/04_analyze_loci.py` | `loci.npz` | ~5 min | **Table III.** Median ρ per locus class, BCa intervals, falsification-criterion-1 verdict. |
| **5** | `scripts/05_make_figures.py` | `table3.json` | seconds | The ρ-vs-tract-length figure, the distribution plot, and `table3.tex` for Section VII. |

Or with make:

```bash
make validate                                   # 0
make demo                                       # 1
make sweep                                      # 2
make extract REF=GRCh38.fa BAM=hg002.chr20.bam \
             VCF=truth.vcf.gz BED=highconf.bed  # 3
make analyze                                    # 4
make ablation                                   # 4, repeated for E0/E1/E2
make figures                                    # 5
```

`make ablation` runs step 4 three times with different error models. That
comparison *is* falsification criterion 3 — you get it for free, before
building anything downstream.

---

## Layout

```
pcana/                  the library — you probably never edit these
  pairhmm.py            pair-HMM forward algorithm (the only real algorithm here)
  emissions.py          E0/E1/E2/E3 error models, interchangeable
  posterior.py          tract-length and genotype posteriors, ρ  ← the core
  tracts.py             homopolymer / STR / control locus discovery
  marginalize.py        Stage 3 plumbing: Eq. (4) with a pluggable predictor
  stats.py              BCa bootstrap, permutation tests
  simulate.py           synthetic reads — for testing only, never for results
scripts/                numbered, run in order
tests/                  pytest wrapper around the validation suite
data/                   gitignored — put BAMs and loci.npz here
results/                gitignored — JSON, figures, LaTeX land here
```

---

## Two things to change in the paper

**1. ρ as defined in Section III is degenerate.** With π ranging over alignment
*paths*, the path count is exponential in read length, so p(π\*|R) ≈ 0 and
ρ ≈ 1 at every locus. Table III would be three rows of 1.0, and Proposition 1's
bound would be true but vacuous.

Define ρ over equivalence classes of paths — paths differing only in *where
inside a homopolymer* the gap sits instantiate the same peptide, so they are
one hypothesis:

```
ρ = 1 − max_g P(g | R)
```

Consequences: exactly computable by one forward pass per hypothesis; no beam
search, so Proposition 4 and Remark 3 can be deleted (the paper gets stronger);
no variation graph needed for Stage 2. Propositions 1–3 survive verbatim — their
proofs only need a normalised posterior and f ∈ [0,1].

**2. The COLO829 truth set is structural variants only** — 68 validated SVs,
essentially no small homopolymer indels, so the "genuine frameshift" row of
Table III would be empty. Run Table III on HG002 instead: Remark 4 already
permits HG002 for alignment-level evaluation, and Table III *is* alignment-level.
GIAB v4.2.1 is the best small-indel truth set that exists and ships with the
high-confidence BED that Table III cannot be interpreted without. Bring
COLO829 (or HCC1395/SEQC2, which does have somatic small-variant truth) back at
Stage 3, when peptides enter.

---

## Three bugs the validation suite caught

Each produced a plausible-looking wrong answer rather than a crash.

**Units error on gap-open probability.** The literature reports indel rates
*per tract*; the pair-HMM consumes a *per-position* transition. Because
transitions out of M must sum to 1, a tract-level rate of 0.3 makes
`t_MM = log(1 − 0.6) = −0.92` nats per base — every extra base of tract length
costs ~1 nat, and the posterior collapses onto the shortest hypothesis
regardless of the data. Correct: `p_pos = 1 − (1 − p_tract)^(1/L)`.

**VAF grid favouring heterozygotes.** A homozygous genotype occupies one cell of
the VAF grid; a het occupies all *n*. Without per-genotype prior normalisation
hets collect *n*× the prior mass by geometry alone, and every clean locus gets a
spurious het call.

**ρ conflating coverage with ambiguity.** Before conditioning on a variant being
called, ρ at clean high-complexity controls was 0.75 — as high as at artifacts.
It was measuring "cannot exclude a 10 %-VAF variant at this depth", which is a
coverage statement, equally true everywhere. Hence `--require-call`.

---

## Preliminary synthetic result — do not cite

Across 12 cells of (depth × VAF × error rate), and again with cross-read error
correlation enabled: **0/12 actionable.** ρ at artifact loci ≈ 0.01. Turning on
correlated error raises the spurious call rate to ~0.33 while leaving ρ ≈ 0.007
— exactly the *confidently wrong* failure the paper's own Proposition 3
discussion identifies, where Proposition 1 then guarantees PCANA reproduces the
baseline's mistake.

This is a simulator, and Section VI-A rightly forbids evaluating on one. Its
only legitimate use is what it was used for: exercising the pipeline, and
revealing that the outcome hinges on cross-read error correlation — a quantity
nobody has measured for this purpose. That tells you what to look at first on
real data.

Be prepared for Table III to fail, and decide now what you write if it does. The
honest fallback is narrower and still publishable: *alignment-posterior
propagation is measurable but bounded below what would change candidate ranking
at realistic coverage.* That promotes Limitation 1 to the abstract.

---

## Mapping to the paper's TODOs

| TODO | Status |
|---|---|
| Table III | `04_analyze_loci.py` — runs now |
| Falsification criterion 1 | Permutation test, reported with verdict |
| Falsification criterion 3 (E1 vs E3) | `make ablation` |
| Falsification criterion 4 (A4, no marginalisation) | `marginalize.py` returns `s_marginal` and `s_map` side by side |
| Beam-width sweep | Not applicable — exact marginalisation, no beam. Replace with the `--delta` hypothesis-width sweep |
| Coverage titration | `02_regime_sweep.py --depths` |
| k-mer size k=21 | Graph only; defer to Stage 3 |
| Bootstrap CIs, permutation tests | `pcana/stats.py`, BCa, 10⁴ resamples |
| Corollary 1 reach diagnostic | `reordering_fraction()` — computable before Stage 3 exists |
| Tables I & II | Stage 3. Do not start until Table III passes |
| Reproducibility statement | This repo, plus exact commands in `GUIDE.md` |

---

## What this repo deliberately does not do

- No graph alignment. Stage 2 doesn't need it; see above.
- No learned emission model. `E3Learned` takes a precomputed per-position
  P(del) track so the transformer stays off the critical path — which is what
  Remark 2's own argument implies it should be.
- The presentation predictor is a stub. **No number it produces means anything.**
- `03_extract_loci.py` needs pysam and has not been run against a real BAM here.
  Everything downstream of it has been tested.

## License

MIT — see [LICENSE](LICENSE). Update the copyright holder before publishing.

---

## Pushing this to GitHub

```bash
cd pcana
git init
git add .
git commit -m "PCANA Stage 2: exact alignment posterior and the rho experiment"
git branch -M main
git remote add origin git@github.com:<you>/pcana.git
git push -u origin main
```

`.gitignore` already excludes BAMs, VCFs, FASTAs, `.npz`, and everything under
`data/` and `results/`. Before the first push, edit the two `TODO Your Name`
placeholders in `LICENSE` and `pyproject.toml`. If you want figures tracked in
the repo, uncomment the last two lines of `.gitignore`.
