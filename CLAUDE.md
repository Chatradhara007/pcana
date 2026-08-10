# PCANA — Stage 2

ρ is defined over tract-length equivalence classes, NOT alignment paths.
Path-level ρ is degenerate (→1 everywhere). See pcana/posterior.py docstring.

Ground truth for what's broken: ANALYSIS.md §2 (F1–F7) and §4 (P0/P1/P2).
Work the P0 list in order. Do not skip to P2.

Rules:
- Never change a number in RUN_REPORT.md or ANALYSIS.md. They are a record.
- Every new script writes JSON to results/ AND is added to run_all.sh.
- Section VI-E is pre-registered. Anything tuned after 2026-07-28 is post-hoc
  and must be labelled as such in output.
- No network in this env for S3/NCBI. Test on synthetic loci; I run real data.
