#!/usr/bin/env python
"""The paper's headline numbers with one convention: Planck 2018 (TT,TE,EE+lowE+lensing) H0 = 67.36, Omega_Lambda = 0.6847,
omega_c = 0.1200, omega_b = 0.02237, omega_nu = 0.000645. One Lambda for both results (for constant Lambda, density = pressure).
Also: the one-error-standard comparison of the sqrt(Lambda) and sqrt(Lambda/3) values (Sec. 5.2), read from the calibrated
SPARC protocol's best fits from an earlier analysis (data/sparc_protocol_fits.txt; not regenerated here).
Run (from the repository root):
    uv run python scripts/headline_numbers.py"""
import math
import re
from pathlib import Path

c, G, hbar, kB = 299792458.0, 6.67430e-11, 1.054571817e-34, 1.380649e-23
MSUN, MPC, LY, GYR, AU, GMSUN = 1.98847e30, 3.0856775814913673e22, 9.4607304725808e15, 3.15576e16, 1.495978707e11, 1.32712440018e20
h, OL, oc, ob, onu = 0.6736, 0.6847, 0.1200, 0.02237, 0.000645
H0 = h * 1e5 / MPC
Lam = 3 * OL * H0**2 / c**2
sL = math.sqrt(Lam)
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


print(f"Planck 2018: H0 = {h*100} km/s/Mpc, Omega_Lambda = {OL}; Lambda = {Lam:.4e} m^-2, sqrt(Lambda) = {sL:.4e} m^-1")
a0 = c**2 * sL / (2 * math.pi)
T = hbar * c * sL / (2 * math.pi * kB)
per = 2 * math.pi / (c * sL) / GYR
print("\n=== the warmth")
print(f"  a0 = c^2 sqrt(Lambda)/2pi = {a0:.4e} m/s^2;  T_N = {T:.3e} K;  period 2pi/(c sqrt(Lambda)) = {per:.1f} Gyr")
print(f"  empty de Sitter: a0 = {a0/math.sqrt(3):.4e}, T = {T/math.sqrt(3):.3e} K, period {per*math.sqrt(3):.1f} Gyr")
print(f"  a0/(c H0) = {a0/(c*H0):.4f} = sqrt(3 OL)/2pi = {math.sqrt(3*OL)/(2*math.pi):.4f}; empty {math.sqrt(OL)/(2*math.pi):.4f};"
      f" classic 1/2pi = {1/(2*math.pi):.4f}; measured 1.20e-10/(c H0) = {1.20e-10/(c*H0):.4f}")
print(f"  c H0/2pi = {c*H0/(2*math.pi):.4e}; c H0/6 = {c*H0/6:.4e}; c H0/a0 = {c*H0/a0:.3f}")
print(f"  variant (pressure clock, Lambda_p = 0.869 Lambda): a0 = {a0*math.sqrt(0.869):.4e} (tests used 1.3926e-10, H0 = 67.4)")
print(f"  a0 ~ H(z) growth to z = 1 (LCDM, Omega_m = {1-OL:.4f}): x{math.sqrt((1-OL)*8 + OL):.3f}")
A = 1e12 / (G * a0) / MSUN
print(f"  deep BTFR normalisation A = 1/(G a0) = {A:.1f} Msun km^-4 s^4")
print(f"  over measured: {a0/1.20e-10 - 1:+.1%} vs 1.20, {a0/1.244e-10 - 1:+.1%} vs 1.244;"
      f" pulls with the +-0.24 systematic: {(a0/1e-10-1.20)/0.24:+.2f}, {(a0/1e-10-1.244)/0.24:+.2f};"
      f" empty value: {(a0/math.sqrt(3)/1e-10-1.20)/0.24:+.2f}, {(a0/math.sqrt(3)/1e-10-1.244)/0.24:+.2f}")
print("\n=== the law's own deviation from Newton (m = 0.38, headline a0): log10(nu - 1)")
for name, d in (("Earth", 1.0), ("Saturn", 9.537), ("Neptune", 30.07), ("1000 AU", 1000.0)):
    x = math.sqrt(GMSUN / (d * AU) ** 2 / a0)
    lg = (-0.38 * x) / math.log(10) - math.log10(1 + 0.62 * x)
    E = 10**lg
    lg = math.log10(E / (1 - E)) if lg > -300 else lg
    print(f"  {name:8s}: x = sqrt(y) = {x:9.2f}, log10(nu-1) = {lg:9.2f}")
print("\n=== the weight")
ell = math.sqrt(3 / Lam)
MN = c**2 / (3 * G * sL)
Oc = oc / h**2
rhoc = Oc * 3 * H0**2 / (8 * math.pi * G)
Mdm = 4 * math.pi / 3 * rhoc * ell**3
r = 2 / (3 * math.sqrt(3))
print(f"  ell = {ell/LY/1e9:.2f} Gly;  M_N = {MN/MSUN:.4e} Msun;  M_dm(ell) = {Mdm/MSUN:.4e} Msun;  ratio {Mdm/MN:.4f}")
print(f"  2/(3 sqrt3) = {r:.5f};  Omega_c/Omega_Lambda (Planck) = {Oc/OL:.4f};  2 G M_N/(c^2 ell) = {2*G*MN/(c**2*ell):.5f};"
      f"  r_N = 1/sqrt(Lambda) = ell/sqrt3; 2 G M_N/c^2 = {2*G*MN/c**2/(1/sL):.4f} r_N = {2*G*MN/c**2/ell:.4f} ell")
a0rho = c * math.sqrt(3 * math.sqrt(3) * G * rhoc / math.pi)
print(f"  a0 = c sqrt(3 sqrt3 G rho_dm/pi) = {a0rho:.4e} (rho_dm = {rhoc:.4e} kg/m^3); over the Lambda value: {a0rho/a0:.5f}")
Ob, Onu = ob / h**2, onu / h**2
Om = (r + Ob + Onu) / (1 + r)
print(f"  Omega_m predicted = {Om:.4f};  Omega_c/Omega_b = {r*(1-Om)/Ob:.3f} (measured {oc/ob:.3f})")
print(f"  all matter inside ell over the limit: {(0.3153/0.6847)/r:.3f};  epoch (constant Lambda): z = 0.5 {r*1.5**3:.2f}, z = 1 {r*8:.2f}")
print(f"  other radii: Nariai radius {Oc/OL/r/3**1.5:.3f}, Hubble radius {Oc/OL/r*OL**1.5:.3f}")
check("a0 = 1.493e-10", abs(a0 - 1.4928e-10) < 2e-14, f"{a0:.4e}")
check("weight mismatch about 0.2% in a0", abs(a0rho / a0 - 1.0018) < 3e-4, f"{a0rho/a0:.5f}")
print("\n=== one error standard: the calibrated SPARC protocol (per-galaxy nuisances), best fits and total errors")
rec = Path(__file__).resolve().parents[1] / "data" / "sparc_protocol_fits.txt"
rows = [l for l in rec.read_text().splitlines() if " P2 " in l and "sigma_ln" in l]
zh, ze, fits, tots = [], [], [], []
for l in rows:
    fit = float(re.search(r"a0 = ([0-9.e+-]+)", l).group(1))
    tot = float(re.search(r"tot ([0-9.]+)", l).group(1))
    H = 67.36
    for hh in ("70", "73"):
        if "consistent " + hh in l:
            H = float(hh)
    if "consistent 67.4" in l:
        H = 67.4
    s = H / 67.36                                        # theory value at the data's distance scale (sqrt(Lambda) ~ H0)
    fits.append(fit); tots.append(tot)
    zh.append(math.log(a0 * s / fit) / tot); ze.append(math.log(a0 / math.sqrt(3) * s / fit) / tot)
print(f"  {len(rows)} best fits (distance treatments x shapes x subsets): {min(fits):.3e} - {max(fits):.3e};"
      f" total error (formal + jackknife + mass-to-light) {min(tots):.3f} - {max(tots):.3f} in ln a0")
print(f"  sqrt(Lambda) value: {min(zh):+.2f} to {max(zh):+.2f} sigma;  empty-universe sqrt(Lambda/3) value: {min(ze):+.2f} to {max(ze):+.2f} sigma")
print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK")
