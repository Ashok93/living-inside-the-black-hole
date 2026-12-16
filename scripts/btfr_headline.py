#!/usr/bin/env python
"""Sec. 4(iii): the galaxy-by-galaxy BTFR from the baryons alone, at the headline a0 = c^2 sqrt(Lambda)/2pi.
Runs the prediction and comparison code (scripts/btfr_predict.py, btfr_compare.py) unchanged except for the value of a0,
in a temporary directory. SPARC data are read from data/sparc/. Default a0 = 1.4928e-10 m/s^2 (Planck 2018: H0 = 67.36, Omega_Lambda = 0.6847).
Run (from the repository root):
    uv run python scripts/btfr_headline.py (about 10 s)"""
import os
import sys
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

A0_NEW = float(sys.argv[1]) if len(sys.argv) > 1 else 1.4928e-10
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
T0 = time.time()
print(f"a0 = {A0_NEW:.4e} m/s^2 (original runs used 1.3926e-10)")
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    os.symlink(DATA / "sparc", tmp / "sparc")
    for name in ("btfr_predict.py", "btfr_compare.py"):
        src = (HERE / name).read_text()
        assert src.count("1.3926e-10") == 1, name
        (tmp / name).write_text(src.replace("1.3926e-10", f"{A0_NEW:.4e}"))
    env = dict(os.environ, OMP_NUM_THREADS="1")
    for name in ("btfr_predict.py", "btfr_compare.py"):
        out = subprocess.run([sys.executable, "-I", name], cwd=tmp, env=env, capture_output=True, text=True, timeout=300)
        print(f"\n===== {name} (rc {out.returncode}) =====")
        print(out.stdout)
        if out.returncode:
            print(out.stderr)
            sys.exit(1)
print(f"done in {time.time() - T0:.1f} s")
