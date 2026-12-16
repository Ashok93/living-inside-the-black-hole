#!/usr/bin/env python
"""a0 over time from the feeding parent . Nothing fitted.
Includes: DESI+CMB+Union3, MUSE 95% corner ranges, RC41/CRISTAL bins, cross-checks.
Rule (premise P2): the dark-energy density is the parent's feeding rate, dM/dt ∝ rho_DE; with P1 (full size now)
    M(z)/M_N = ∫_0^{t(z)} rho_DE dt / ∫_0^{t0} rho_DE dt,      a0(z)/a0(0) = T_hole(M(z))/T_N   (P4, Bousso-Hawking).
Run (from the repository root):
    uv run python scripts/parent_feeding_time_check.py
Units: G = c = 1, Lambda = 1 for the hole (M_N = 1/3, T_N = 1/2pi); cosmic time in 1/H0 (cancels in M/M_N).
Inputs (MEASURED): Planck 2018 Omega_m = 0.3153; DESI DR2 (arXiv:2503.14738, Table 5) w0waCDM fits:
  DESI+CMB+Pantheon+ Om 0.3114, w0 -0.838, wa -0.62; DESI+CMB+DESY5 Om 0.3191, w0 -0.752, wa -0.86;
  DESI+CMB+Union3 Om 0.3275, w0 -0.667, wa -1.09 (H0 cancels in every ratio here).
  MUSE-DARK III (Ciocan et al. 2026, A&A 709, L16): a0(z) = a0(0) + a1 z, a0(0) = 1.0 +- 0.04, a1 = 1.59 +- 0.10 (95%).
  RC41 (Genzel et al. 2020) and CRISTAL (Lee et al. 2025) best-fit bins (a0 / a0(0))."""
import time
import numpy as np
from scipy.integrate import quad, solve_ivp

T0 = time.time()
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}", flush=True)


def T_hole_ratio(M):
    """T_hole(M)/T_N, M in units where M_N = 1/3 (Bousso-Hawking normalised hole horizon)."""
    phi = np.arccos(-3 * M)
    r = 2 * np.cos(phi / 3 - 2 * np.pi * np.arange(3) / 3)
    rc, rb = np.sort(r[r > 0])[::-1]
    return (M / rb**2 - rb / 3) / np.sqrt(1 - (9 * M**2) ** (1 / 3))


def a0_of_m(m):
    """a0(z)/a0(0) for a parent at fraction m = M/M_N of full size."""
    return T_hole_ratio(min(m, 1 - 1e-12) / 3)


# ---- dark-energy histories: x(a) = rho_DE(a)/rho_crit,0 ; E(a) = H/H0 (flat, radiation negligible)
def cpl(Om, w0, wa):
    return Om, (lambda a: (1 - Om) * a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a)))


def our_law(Om=0.3153):
    """Our dark-energy law (muralidharan2026): w = -1 - q/3, i.e. d ln rho_DE / d ln a = q, solved self-consistently."""
    def rhs(lna, y):
        a = np.exp(lna); m = Om * a**-3; x = y[0]; E2 = m + x
        return [x * (-1 + 1.5 * m / E2) / (1 + 0.5 * x / E2)]
    sol = solve_ivp(rhs, [0, np.log(1e-8)], [1 - Om], dense_output=True, rtol=1e-11, atol=1e-16)
    return Om, (lambda a: sol.sol(np.log(a))[0])


def lambda_const(Om=0.3153):
    return Om, (lambda a: (1 - Om) + 0 * a)


class Feeding:
    """Feeding integral F(a) = ∫_0^t rho_DE dt (units rho_c0/H0), M/M_N = F(a)/F(1)."""
    def __init__(self, model):
        self.Om, self.x = model
        self.E = lambda a: np.sqrt(self.Om * a**-3 + self.x(a))
        # integrate in u = ln a (smooth), split into pieces
        g = lambda u: self.x(np.exp(u)) / self.E(np.exp(u))
        self.g = g
        self.F1 = self.F(1.0)

    def F(self, a):
        edges = np.unique(np.r_[np.log(1e-8), np.log(1e-3), np.log(0.05), np.log(0.2), np.log(0.5), 0.0])
        edges = edges[edges < np.log(a)]
        edges = np.r_[edges, np.log(a)]
        return sum(quad(self.g, edges[i], edges[i + 1], limit=200, epsabs=0, epsrel=1e-11)[0] for i in range(len(edges) - 1))

    def m(self, z):
        return self.F(1 / (1 + z)) / self.F1

    def R(self, z):
        return a0_of_m(self.m(z))

    def t(self, a):
        return quad(lambda u: 1 / self.E(np.exp(u)), np.log(1e-8), np.log(a), limit=300, epsabs=0, epsrel=1e-11)[0]


MODELS = [("our dark-energy law (w = -1 - q/3)", our_law()),
          ("constant Lambda (Planck 2018)", lambda_const()),
          ("DESI+CMB+Pantheon+ w0wa", cpl(0.3114, -0.838, -0.62)),
          ("DESI+CMB+DESY5 w0wa", cpl(0.3191, -0.752, -0.86)),
          ("DESI+CMB+Union3 w0wa", cpl(0.3275, -0.667, -1.09))]
SHORT = dict(zip([m[0] for m in MODELS], ["ours", "Lambda", "P+", "DESY5", "U3"]))
MUSE_A0, MUSE_A1 = 1.0, 1.59
MUSE_CORNERS = [(a, b) for a in (0.96, 1.04) for b in (1.49, 1.69)]
RC_BINS = [("RC41, z 0.6-1.2", (0.6, 0.9, 1.2), "0.86"), ("RC41, z 1.2-2.5", (1.2, 1.85, 2.5), "0.54"),
           ("CRISTAL, z 4.4-5.7", (4.4, 5.0, 5.7), "~1")]


def muse(z, a=MUSE_A0, b=MUSE_A1):
    return a + b * z


def known_cases():
    print("=== 1. Known cases ===")
    check("small M: T_hole/T_N -> 3M_N/4M", abs(T_hole_ratio(1 / 3 * 1e-6) / 0.75e6 - 1) < 1e-3)
    check("M -> M_N: T_hole/T_N -> 1", abs(T_hole_ratio(1 / 3 * (1 - 1e-10)) - 1) < 1e-3)
    check("0.9 M_N -> 1.232, 0.5 M_N -> 2.081 (Table 1)", abs(a0_of_m(0.9) - 1.232) < 1e-3 and abs(a0_of_m(0.5) - 2.081) < 1e-3)
    fl = Feeding(lambda_const())
    tr = fl.t(0.5) / fl.t(1.0)
    check("constant dark energy: steady feeding, M/M_N = t/t0 (z = 1)", abs(fl.m(1.0) - tr) < 1e-8, f"{fl.m(1.0):.4f} vs {tr:.4f}")
    print(f"  constant Lambda: H0 t0 = {fl.t(1.0):.4f}; M/M_N at z = 1 equals t(z=1)/t0 = {tr:.3f}")
    # cross-check against a direct integration (quad in a from 1e-8) for one CPL model
    Om, x = cpl(0.3114, -0.838, -0.62)
    E = lambda a: np.sqrt(Om * a**-3 + x(a))
    rec = quad(lambda s: x(s) / (s * E(s)), 1e-8, 0.5, limit=200)[0] / quad(lambda s: x(s) / (s * E(s)), 1e-8, 1.0, limit=200)[0]
    check("matches a direct integration (DESI+CMB+Pantheon+, M/M_N at z = 1)", abs(Feeding(cpl(0.3114, -0.838, -0.62)).m(1.0) - rec) < 1e-6,
          f"{rec:.5f}")


def main():
    known_cases()
    print("\n=== 2. The feeding parent: M(z)/M_N and a0(z)/a0(0) (P1 normalisation, nothing fitted) ===")
    res = {}
    for lab, mod in MODELS:
        f = Feeding(mod)
        R = f.R
        res[lab] = f
        print(f"{lab:36s} M/M_N at z=0.4,1,1.2: {f.m(0.4):.3f} {f.m(1.0):.3f} {f.m(1.2):.3f} | a0(1)/a0(0)={R(1.0):.3f} "
              f"rise 0.4->1.2={R(1.2) / R(0.4):.3f} | a0(2)/a0(1)={R(2) / R(1):.3f} a0(3)/a0(2)={R(3) / R(2):.3f} "
              f"| a0(2)/a0(0)={R(2):.2f} a0(3)/a0(0)={R(3):.2f}")
    ours = res[MODELS[0][0]]
    check("our law: a0(1)/a0(0) = 2.61, rise 1.818, a0(2)/a0(1) = 1.88, a0(3)/a0(2) = 1.65 (reference values)",
          abs(ours.R(1) - 2.61) < 0.005 and abs(ours.R(1.2) / ours.R(0.4) - 1.818) < 0.0005
          and abs(ours.R(2) / ours.R(1) - 1.880) < 0.0005 and abs(ours.R(3) / ours.R(2) - 1.653) < 0.0005)
    lam = res[MODELS[1][0]]
    check("constant Lambda: 2.39, 1.652 (reference values)", abs(lam.R(1) - 2.39) < 0.005 and abs(lam.R(1.2) / lam.R(0.4) - 1.652) < 0.0005)
    pp = res[MODELS[2][0]]
    check("DESI+CMB+Pantheon+: 3.02, 2.060 (reference values)", abs(pp.R(1) - 3.02) < 0.005 and abs(pp.R(1.2) / pp.R(0.4) - 2.060) < 0.0005)

    print("\n=== 3. MUSE-DARK III against its own fitted a0(0) = 1.0 (calibration-free within the survey) ===")
    r1 = muse(1.0) / muse(0.0)
    c1 = [muse(1.0, a, b) / a for a, b in MUSE_CORNERS]
    rr = muse(1.2) / muse(0.4)
    cr = [muse(1.2, a, b) / muse(0.4, a, b) for a, b in MUSE_CORNERS]
    print(f"  MUSE a0(1)/a0(0) = {r1:.3f} [{min(c1):.3f}-{max(c1):.3f}] (95% corners); rise a0(1.2)/a0(0.4) = {rr:.3f} "
          f"[{min(cr):.3f}-{max(cr):.3f}]")
    for lab, f in res.items():
        a, b = f.R(1.0), f.R(1.2) / f.R(0.4)
        ina = min(c1) <= a <= max(c1)
        inb = min(cr) <= b <= max(cr)
        print(f"  {lab:36s} {a:.3f} ({'inside' if ina else 'outside'})   rise {b:.3f} ({'inside' if inb else 'outside'})")
    check("our law inside both MUSE 95% ranges", min(c1) <= ours.R(1) <= max(c1) and min(cr) <= ours.R(1.2) / ours.R(0.4) <= max(cr))

    print("\n=== 4. RC41 / CRISTAL bins (best-fit a0 / a0(0)) against the feeding parent ===")
    for name, (lo, mid, hi), data in RC_BINS:
        line = f"  {name:20s} data {data:5s} |"
        for lab, f in res.items():
            p = [f.R(z) for z in (lo, mid, hi)]
            line += f" {SHORT[lab]} x{p[1]:.2f} ({p[0]:.2f}-{p[2]:.2f});"
        print(line)
    for name, (lo, mid, hi), data in RC_BINS:
        p = [ours.R(z) for z in (lo, mid, hi)]
        print(f"  our law, {name:20s}: x{p[1]:.2f} (x{p[0]:.2f}-x{p[2]:.2f} across the bin) against {data}")

    print("\n=== 4b. Milgrom 2017 (arXiv:1703.06110): ~4 a0 at z ~ 2 'all but excluded' (six Genzel et al. 2017 discs) ===")
    for lab, f in res.items():
        print(f"  {lab:36s} a0(2)/a0(0) = {f.R(2.0):.2f}")
    zg = (0.854, 1.500, 1.613, 2.196, 2.242, 2.383)          # Milgrom's Table I redshifts
    print("  our law at the six redshifts: " + ", ".join(f"z {z:.3f}: {ours.R(z):.2f}" for z in zg))
    print(f"  reference: a0 ~ (1+z)^(3/2) gives {3 ** 1.5:.2f} at z = 2 (Milgrom: excluded)")
    check("our law a0(2)/a0(0) = 4.90; constant Lambda 3.89", abs(ours.R(2) - 4.90) < 0.005 and abs(lam.R(2) - 3.89) < 0.005)

    print("\n=== 5. When the feeding peaked (our law: d ln rho_DE / d ln a = q = 0) ===")
    Om, x = our_law()
    zs = np.linspace(0, 3, 30001)
    q = [(-1 + 1.5 * Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + x(1 / (1 + z)))) /
         (1 + 0.5 * x(1 / (1 + z)) / (Om * (1 + z) ** 3 + x(1 / (1 + z)))) for z in zs]
    zq = zs[np.argmin(np.abs(q))]
    print(f"  our law: feeding rate (rho_DE) peaked at z = {zq:.3f} (q = 0, onset of acceleration); q0 = {q[0]:.3f};"
          f" rho_DE(z=1)/rho_DE0 = {x(0.5) / x(1.0):.3f}, rho_DE(z=3)/rho_DE0 = {x(0.25) / x(1.0):.3f}")

    for lab, (Om_, w0, wa) in (("DESI+CMB+Pantheon+", (0.3114, -0.838, -0.62)), ("DESI+CMB+DESY5", (0.3191, -0.752, -0.86)),
                               ("DESI+CMB+Union3", (0.3275, -0.667, -1.09))):
        ap = 1 - (-1 - w0) / wa                     # rho_DE peaks where w(a) = -1
        print(f"  {lab}: rho_DE peaked at z = {1 / ap - 1:.3f} (w = -1)")

    print("\n=== 6. Curves for Fig. 6 (a0(z)/a0(0)) ===")
    for z in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        print(f"  z = {z:3.1f}: " + "  ".join(f"{SHORT[lab]} {f.R(z):6.3f}" for lab, f in res.items()))
    print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   [{time.time() - T0:.2f} s]")
    return res


if __name__ == "__main__":
    main()
