# Within-sample rise of a0 in MUSE-DARK III (Ciocan et al. 2026) against a0 ∝ H(z) and against an earlier reading
# (parent at full size throughout; data/a0z_full_size_parent.csv). Run: uv run python scripts/muse_a0z_compare.py
import numpy as np, time
from pathlib import Path
t0 = time.time()
z, rL, rO = np.loadtxt(Path(__file__).resolve().parents[1] / "data" / "a0z_full_size_parent.csv", delimiter=",", skiprows=1, unpack=True)
ours = lambda zz: np.interp(zz, z, rO)                # earlier reading: full-size parent, our dark-energy law
Hz = lambda zz: np.sqrt(0.315*(1+zz)**3 + 0.685)      # a0 ∝ H(z) (Milgrom-type cH/2π)
muse = lambda zz, a=1.0, b=1.59: a + b*zz             # their linear fit, 1e-10 m/s^2
for z1, z2 in [(0.4, 1.2), (0.62, 1.08), (0.33, 1.44)]:
    rm = muse(z2)/muse(z1)
    lo, hi = (muse(z2, 1.04, 1.49)/muse(z1, 1.04, 1.49), muse(z2, 0.96, 1.69)/muse(z1, 0.96, 1.69))
    print(f"a0(z={z2})/a0(z={z1}):  MUSE {rm:.2f} [{lo:.2f}-{hi:.2f}, 95% formal]   ours {ours(z2)/ours(z1):.3f}"
          f"   pure Lambda 1.000   H(z) {Hz(z2)/Hz(z1):.2f}")
print("(z=0.62,1.08 are where MUSE's quoted lowest/highest quartile values 1.99/2.71 sit on their own fit)")
print(f"absolute at z=1: MUSE 2.38 (+0.12/-0.10, 95%);  ours {1.3926*ours(1.0):.2f} (earlier reading), "
      f"{1.494:.2f} (pure Lambda);  Milgrom cH/2pi from 1.2 today: {1.2*Hz(1.0):.2f}")
print(f"MUSE's own z=0 extrapolation: 1.0 (vs SPARC 1.2, MIGHTEE-HI z<0.08 1.69, ours 1.39-1.49)")
print(f"[{time.time()-t0:.3f}s]")
