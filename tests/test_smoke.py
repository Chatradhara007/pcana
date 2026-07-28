"""pytest wrapper around the validation suite, so CI can run it.

    pytest -q

Each test corresponds to a claim in the paper. A failure means the code is
not testing that claim, it is assuming it.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_validation_suite_passes():
    r = subprocess.run(
        [sys.executable, os.path.join(ROOT, "scripts", "00_validate.py")],
        capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stdout + r.stderr


def test_library_imports():
    sys.path.insert(0, ROOT)
    import pcana  # noqa: F401
    from pcana.posterior import locus_posterior, genotype_posterior  # noqa: F401
    from pcana.pairhmm import forward_loglik  # noqa: F401
