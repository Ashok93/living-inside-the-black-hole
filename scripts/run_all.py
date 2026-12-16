#!/usr/bin/env python
"""Re-run every script behind the numbers, tables and figures of 'Living Inside the Black Hole'.
Run from the repository root (single thread; about 15 s):
    uv run python scripts/run_all.py
Writes outputs/<script>_out.txt and outputs/runtimes.tsv; make_figures.py rewrites paper/figs/*.pdf.
outputs/cmb_bao_check_out.txt is shipped, not regenerated: it needs the Planck 2018 likelihoods (see README)."""
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

# (script, what it computes, regex of the key output line)
JOBS = [
    ("nariai_checks.py", "Schwarzschild-de Sitter closed forms; Nariai limit; Bousso-Hawking temperatures; hole family; epoch; look-elsewhere",
     r"kappa_b = 1\.000545|CHECKS"),
    ("headline_numbers.py", "a0, T_N, period; masses and radii; the weight's numbers; one-error-standard SPARC comparison", r"a0 = c\^2|CHECKS"),
    ("galaxy_law_checks.py", "the galaxy law: limits, BTFR normalisation, Bose-Einstein form, hole temperatures", r"CHECKS"),
    ("btfr_headline.py", "the baryonic Tully-Fisher relation from the baryons alone at the headline a0 (SPARC)", r"s = |done in"),
    ("weight_vs_desi.py", "predicted Omega_m against DESI DR2 (Table 5)", r"LCDM DESI\+CMB"),
    ("flush_bookkeeping_check.py", "the flush: Misner-Sharp count, one throat-full, the pie, Omega_m, one-line form", r"throat-full / M_N =|CHECKS"),
    ("ordinary_matter_check.py", "the flush against Planck, Planck+BAO and DESI DR2; chance counts; Verlinde", r"SM matter \(b \+ nu\)  :|CHECKS"),
    ("neutrinos_from_flush.py", "neutrino-mass sum and the flip to omega_b", r"sum m_nu = 0\.0|CHECKS"),
    ("parent_feeding_time_check.py", "a0 over time from the feeding parent; MUSE-DARK III; RC41/CRISTAL; Milgrom 2017", r"CHECKS"),
    ("parent_asymptotic_check.py", "the feeding ahead: m0 bounds from Planck", r"1 sigma:|CHECKS"),
    ("muse_a0z_compare.py", "MUSE-DARK III within-sample ratios against a0 proportional to H(z)", r"a0\(z=1\.2\)/a0\(z=0\.4\)"),
    ("make_figures.py", "Figures 2-6 (paper/figs/)", r"total time"),
]


def main():
    t0 = time.time()
    tsv, bad = ["script\treturncode\twall_s"], []
    for script, what, pat in JOBS:
        t = time.time()
        res = subprocess.run([sys.executable, "-I", script], cwd=HERE, env=ENV, capture_output=True, text=True, timeout=300)
        dt = time.time() - t
        (OUT / f"{script[:-3]}_out.txt").write_text(res.stdout + res.stderr)
        keys = [ln.strip() for ln in res.stdout.splitlines() if re.search(pat, ln)]
        print(f"{script:30s} rc={res.returncode} {dt:6.2f} s  | {keys[0][:100] if keys else '(no key line)'}", flush=True)
        tsv.append(f"{script}\t{res.returncode}\t{dt:.2f}")
        if res.returncode:
            bad.append(script)
    (OUT / "runtimes.tsv").write_text("\n".join(tsv) + "\n")
    print(f"\n{len(JOBS)} scripts, {len(JOBS) - len(bad)} returned 0{'; FAILED: ' + ', '.join(bad) if bad else ''};"
          f" total wall {time.time() - t0:.1f} s", flush=True)
    print("outputs/cmb_bao_check_out.txt (Sec. 9.1) is shipped, not regenerated.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
