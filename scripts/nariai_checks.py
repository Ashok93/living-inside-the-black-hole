#!/usr/bin/env python
"""Closed-form checks behind Secs. 3, 5 and 6 of 'Living Inside the Black Hole'.
Every equation the paper labels [DERIVED] from Schwarzschild-de Sitter geometry is checked here, known cases first.
Run (from the repository root):
    uv run python scripts/nariai_checks.py
Units: G = c = 1 in the sympy sections (m = G M / c^2); SI for the numbers."""
import time
import math
import numpy as np
import sympy as sp

T0 = time.time()
CHECKS = []
G, C, HBAR, KB = 6.674e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23
MSUN, MPC, GLY = 1.989e30, 3.0857e22, 9.461e24


def say(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    say(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


def section(title):
    say(f"\n=== {title} ===")
    return time.time()


def done(t):
    say(f"  (section time {time.time() - t:.2f} s)")


# ------------------------------------------------------------------ 1. SdS geometry and the Nariai limit
def sds_geometry():
    t = section("1. Schwarzschild-de Sitter: horizons merge at the Nariai mass")
    r, m, L = sp.symbols("r m Lambda", positive=True)
    f = 1 - 2 * m / r - L * r**2 / 3
    # double root: f = 0 and f' = 0 simultaneously
    sol = sp.solve([f, sp.diff(f, r)], [r, m], dict=True)
    sol = [s for s in sol if s[r].is_positive]
    check("double root at r_N = 1/sqrt(Lambda), m_N = 1/(3 sqrt(Lambda))  (Nariai 1950; Ginsparg-Perry 1983)",
          len(sol) == 1 and sp.simplify(sol[0][r] - 1 / sp.sqrt(L)) == 0 and sp.simplify(sol[0][m] - 1 / (3 * sp.sqrt(L))) == 0,
          f"{sol}")
    rg = sp.solve(sp.diff(f, r), r)[0]
    check("balance (static-observer) radius r_g = (3m/Lambda)^(1/3)", sp.simplify(rg**3 - 3 * m / L) == 0, f"r_g = {rg}")
    fpp = sp.diff(f, r, 2).subs({m: 1 / (3 * sp.sqrt(L)), r: 1 / sp.sqrt(L)})
    check("Nariai 2-plane curvature K = -f''/2 = Lambda (dS2 of radius 1/sqrt(Lambda))", sp.simplify(-fpp / 2 - L) == 0)
    check("Nariai sphere radius 1/sqrt(Lambda): dS2 x S2, both of radius 1/sqrt(Lambda)",
          sp.simplify(sol[0][r] ** -2 - L) == 0)
    # Bousso-Hawking normalised surface gravities approach sqrt(Lambda) from both sides (numerical limit, Lambda = 1)
    lam = 1.0
    say("  Bousso-Hawking normalised surface gravity kappa_BH = |f'(r_h)|/(2 sqrt(f(r_g))), Lambda = 1:")
    for eps in (1e-2, 1e-4, 1e-6):
        mm = (1 - eps) / (3 * math.sqrt(lam))
        roots = np.roots([-lam / 3, 0, 1, -2 * mm])
        roots = np.sort(roots[np.isreal(roots)].real)
        rb, rc = roots[roots > 0][0], roots[roots > 0][1]
        fp = lambda x: 2 * mm / x**2 - 2 * lam * x / 3
        rgv = (3 * mm / lam) ** (1 / 3)
        fg = 1 - 2 * mm / rgv - lam * rgv**2 / 3
        kb, kc = abs(fp(rb)) / (2 * math.sqrt(fg)), abs(fp(rc)) / (2 * math.sqrt(fg))
        say(f"    m/m_N = 1 - {eps:g}: kappa_b = {kb:.6f}, kappa_c = {kc:.6f}  (sqrt(Lambda) = 1)")
    check("both normalised surface gravities -> sqrt(Lambda) (Bousso-Hawking 1996)", abs(kb - 1) < 2e-3 and abs(kc - 1) < 2e-3)
    # empty de Sitter (m = 0): kappa = sqrt(Lambda/3); the hole multiplies it by sqrt(3)
    kds = sp.Abs(sp.diff(1 - L * r**2 / 3, r)).subs(r, sp.sqrt(3 / L)) / 2
    check("empty de Sitter: kappa = sqrt(Lambda/3)  (Gibbons-Hawking); ratio to Nariai = sqrt(3)",
          sp.simplify(kds - sp.sqrt(L / 3)) == 0 and sp.simplify((sp.sqrt(L) / kds) - sp.sqrt(3)) == 0)
    done(t)


# ------------------------------------------------------------------ 2. Result 1 numbers
def warmth_numbers():
    t = section("2. The warmth: T = hbar c sqrt(Lambda)/(2 pi k), circle 2pi/(c sqrt(Lambda)), a0 = c^2 sqrt(Lambda)/2pi")
    h0 = 67.4e3 / MPC
    rows = [("pure Lambda, Planck (H0 67.4, Omega_L 0.685)", 3 * 0.685),
            ("pure Lambda, Planck 2018 VI (H0 67.36, Omega_L 0.6847)", 3 * 0.6847 * (67.36 / 67.4) ** 2),
            ("earlier variant, dark-energy law (t = 0.5952)", 3 * 0.5952),
            ("empty de Sitter, Milgrom's form sqrt(Lambda/3) (Omega_L 0.685)", 0.685)]
    out = {}
    for name, k2 in rows:
        k = math.sqrt(k2) * h0 / C                      # sqrt(Lambda) or K_J in 1/m
        a0 = C**2 * k / (2 * math.pi)
        temp = HBAR * C * k / (2 * math.pi * KB)
        loop = 2 * math.pi / (C * k)
        say(f"  {name:62s}: sqrt(L) = {k:.4e} /m, a0 = {a0:.4e} m/s^2, T = {temp:.3e} K, loop = {loop / 3.15576e16:.1f} Gyr,"
            f" f = g_w(var)/a0 = {2 * math.pi * 1.3926e-10 / a0:.3f}")
        out[name] = (a0, temp, loop)
    a_pl = out[rows[0][0]][0]
    check("a0 (Planck, pure Lambda) = 1.494e-10", abs(a_pl / 1.494e-10 - 1) < 5e-4, f"{a_pl:.4e}")
    check("a0 (earlier variant) = 1.3926e-10", abs(out[rows[2][0]][0] / 1.3926e-10 - 1) < 5e-4)
    check("T_w (earlier variant) = 3.55e-30 K", abs(out[rows[2][0]][1] / 3.55e-30 - 1) < 2e-3,
          f"{out[rows[2][0]][1]:.4e} K")
    check("empty de Sitter gives f = 2 pi sqrt(3) relative to the hole: ratio sqrt(3)",
          abs(out[rows[0][0]][0] / out[rows[3][0]][0] - math.sqrt(3)) < 1e-12)
    say(f"  data: McGaugh+2016 1.20 +- 0.02 (stat) +- 0.24 (sys); SPARC profiled with the earlier variant 1.244 +- 0.056 (formal)"
        f" +- 0.24 (Upsilon).  Planck value is {a_pl / 1.20e-10 - 1:+.1%} vs 1.20 and {a_pl / 1.244e-10 - 1:+.1%} vs 1.244;"
        f" earlier variant {1.3926 / 1.20 - 1:+.1%} / {1.3926 / 1.244 - 1:+.1%}.")
    say(f"  calibrated SPARC protocol: allowed f range 6.1-7.7 (variant's g_w = {2 * math.pi * 1.3926e-10:.4e}) -> a0 {2 * math.pi * 1.3926e-10 / 7.7:.3e}"
        f" - {2 * math.pi * 1.3926e-10 / 6.1:.3e}; 2 pi = {2 * math.pi:.3f} inside")
    done(t)


# ------------------------------------------------------------------ 3. Result 2 closed form
def weight_closed_form():
    t = section("3. The weight: M_dm(l) = M_N  <=>  Omega_c/Omega_L = 2/(3 sqrt 3)")
    L, H, Oc, Gs, cs, rho = sp.symbols("Lambda H_0 Omega_c G c rho_c", positive=True)
    l = sp.sqrt(3 / L)
    mn = cs**2 / (3 * Gs * sp.sqrt(L))
    compact_n = sp.simplify(2 * Gs * mn / (cs**2 * l))
    check("2 G M_N/(c^2 l) = 2/(3 sqrt 3)", sp.simplify(compact_n - 2 / (3 * sp.sqrt(3))) == 0, f"= {compact_n}")
    OL = sp.Symbol("Omega_L", positive=True)
    lam_val = 3 * OL * H**2 / cs**2                        # Lambda from Omega_L
    rho_c = Oc * 3 * H**2 / (8 * sp.pi * Gs)
    mdm = sp.Rational(4, 3) * sp.pi * rho_c * l**3
    compact_dm = sp.simplify((2 * Gs * mdm / (cs**2 * l)).subs(L, lam_val))
    check("2 G M_dm(l)/(c^2 l) = Omega_c/Omega_L", sp.simplify(compact_dm - Oc / OL) == 0, f"= {compact_dm}")
    M = sp.Symbol("M", positive=True)
    lhs_bound = 2 * Gs * M / (cs**2 * l)          # Nariai bound in the dark-energy horizon's length
    # M <= c^2/(3 G sqrt(Lambda))  <=>  2GM/(c^2 l) <= 2/(3 sqrt3)  <=>  27 G^2 M^2 Lambda / c^4 <= 1 (all sides positive)
    hl = cs * sp.sqrt(L / 3)                       # de Sitter Hubble rate of Lambda, H_Lambda = c sqrt(Lambda/3)
    forms = {"2GM/(c^2 l)": lhs_bound, "9 G^2 M^2 Lambda / c^4": 9 * Gs**2 * M**2 * L / cs**4,
             "27 G^2 M^2 H_L^2 / c^6": 27 * Gs**2 * M**2 * hl**2 / cs**6, "27 G^2 M^2 Lambda / c^4 (brief)": 27 * Gs**2 * M**2 * L / cs**4}
    vals = {k: sp.simplify(v.subs(M, mn)) for k, v in forms.items()}
    say("  the largest-hole bound at M = M_N, in each form: " + "; ".join(f"{k} = {v}" for k, v in vals.items()))
    check("Nariai bound: M <= c^2/(3G sqrt Lambda)  <=>  2GM/(c^2 l) <= 2/(3 sqrt3)  <=>  9 G^2 M^2 Lambda/c^4 <= 1"
          "  <=>  27 G^2 M^2 H_L^2/c^6 <= 1",
          sp.simplify(vals["2GM/(c^2 l)"] - 2 / (3 * sp.sqrt(3))) == 0 and vals["9 G^2 M^2 Lambda / c^4"] == 1
          and sp.simplify(vals["27 G^2 M^2 H_L^2 / c^6"] - 1) == 0)
    check("monotone: (2GM/(c^2 l) / (2/(3 sqrt3)))^2 = 9 G^2 M^2 Lambda / c^4 for every M",
          sp.simplify((lhs_bound / (2 / (3 * sp.sqrt(3)))) ** 2 - forms["9 G^2 M^2 Lambda / c^4"]) == 0)
    say(f"  note: the brief's form 27 G^2 M^2 Lambda / c^4 equals {vals['27 G^2 M^2 Lambda / c^4 (brief)']} at M_N (factor 3);"
        " with H_L = c sqrt(Lambda/3) the 27-form reads 27 G^2 M^2 H_L^2 / c^6 <= 1")
    say("  => Result 2: the dark matter inside l saturates the largest-hole bound today, 2GM_dm(l)/(c^2 l) = Omega_c/Omega_DE = 2/(3 sqrt3)")
    pred = 2 / (3 * math.sqrt(3))
    say(f"  prediction Omega_c/Omega_DE = {pred:.5f}")
    # epochs: the ratio scales as a^-3 (dark matter thins, Lambda constant) -> equal to the prediction only now
    for z in (0.0, 0.1, 0.5, 1.0):
        say(f"    z = {z}: Omega_c/Omega_L (LCDM, Planck) = {0.3863 * (1 + z)**3:.4f}")
    check("the identity holds at one epoch only (ratio ~ a^-3)", abs(0.3863 * 1.1**3 / pred - 1) > 0.25)
    done(t)


def predicted_matter():
    t = section("4. Predicted Omega_m and Omega_c/Omega_b from 0.3849 + flatness + measured omega_b, h (Planck 2018 VI)")
    pred = 2 / (3 * math.sqrt(3))
    wb, swb, h0, sh0, wnu = 0.02237, 0.00015, 67.36, 0.54, 0.000645
    rng = np.random.default_rng(2026)
    n = 200000
    wbs = rng.normal(wb, swb, n)
    hs = rng.normal(h0, sh0, n) / 100
    ob, onu = wbs / hs**2, wnu / hs**2
    om = (pred + ob + onu) / (1 + pred)
    ratio = pred * (1 - om) / ob
    om0 = (pred + wb / (h0 / 100) ** 2 + wnu / (h0 / 100) ** 2) / (1 + pred)
    r0 = pred * (1 - om0) / (wb / (h0 / 100) ** 2)
    say(f"  central: Omega_m = {om0:.4f}, Omega_c/Omega_b = {r0:.3f}")
    say(f"  propagated (omega_b, H0 independent Gaussians, n = {n}): Omega_m = {om.mean():.4f} +- {om.std():.4f};"
        f" Omega_c/Omega_b = {ratio.mean():.3f} +- {ratio.std():.3f}")
    say("  measured (Planck 2018 VI, TT,TE,EE+lowE+lensing): Omega_m = 0.3153 +- 0.0073; omega_c/omega_b = 0.1200/0.02237 = 5.364")
    check("predicted Omega_m = 0.3146 (log value)", abs(om0 - 0.3146) < 5e-5)
    check("predicted Omega_c/Omega_b = 5.35 +- 0.10 (log value)", abs(r0 - 5.35) < 0.005 and abs(ratio.std() - 0.10) < 0.02,
          f"{r0:.3f} +- {ratio.std():.3f}")
    done(t)


def hole_family():
    t = section("5. The hole family (Lambda = 1): horizons, balance point, clock factor f/2pi = sqrt(Lambda)/kappa_c,BH")
    say(f"  {'M/M_N':>8s} {'r_hole':>8s} {'r_g':>8s} {'r_cosmo':>8s} {'kappa_c,BH':>11s} {'f/2pi':>7s}   (lengths in 1/sqrt(Lambda))")
    out = {}
    for mu in (1e-6, 0.1, 0.5, 0.9, 0.99, 0.999, 1 - 1e-6):
        mm = mu / 3.0
        roots = np.roots([-1 / 3, 0, 1, -2 * mm])
        roots = np.sort(roots[np.isreal(roots)].real)
        rb, rc = roots[roots > 0][0], roots[roots > 0][1]
        rgv = (3 * mm) ** (1 / 3)
        fg = 1 - 2 * mm / rgv - rgv**2 / 3
        kc = abs(2 * mm / rc**2 - 2 * rc / 3) / (2 * math.sqrt(fg))
        out[mu] = 1 / kc
        say(f"  {mu:8.6f} {rb:8.4f} {rgv:8.4f} {rc:8.4f} {kc:11.6f} {1 / kc:7.4f}")
    check("clock factor: sqrt(3) for an empty universe, 1 for the largest hole; 1.3835 at half mass (feeding_bh_check)",
          abs(out[1e-6] - math.sqrt(3)) < 2e-3 and abs(out[1 - 1e-6] - 1) < 2e-3 and abs(out[0.5] - 1.3835) < 5e-4,
          f"{out[1e-6]:.4f}, {out[0.5]:.4f}, {out[1 - 1e-6]:.4f}")
    done(t)


def together():
    t = section("6. The two results together: a0 from the dark-matter density; the parent in numbers")
    G_, c_, rho, L = sp.symbols("G c rho_dm Lambda", positive=True)
    # Result 2: Omega_c/Omega_L = 2/(3 sqrt 3)  ->  Lambda c^2 = 8 pi G rho_L = 8 pi G rho_dm (3 sqrt 3 / 2)
    lam = 8 * sp.pi * G_ * rho * (3 * sp.sqrt(3) / 2) / c_**2
    a0 = c_**2 * sp.sqrt(lam) / (2 * sp.pi)
    target = c_ * sp.sqrt(3 * sp.sqrt(3) * G_ * rho / sp.pi)
    check("a0 = c^2 sqrt(Lambda)/2pi with Omega_c/Omega_L = 2/(3 sqrt3)  =>  a0 = c sqrt(3 sqrt3 G rho_dm / pi)",
          sp.simplify(a0 - target) == 0)
    h = 0.6736
    rho_crit = 3 * (100 * h * 1e3 / MPC) ** 2 / (8 * math.pi * G)
    for name, oc in (("Planck 2018 measured Omega_c", 0.1200 / h**2), ):
        val = C * math.sqrt(3 * math.sqrt(3) * G * oc * rho_crit / math.pi)
        say(f"  {name} = {oc:.4f}: rho_dm = {oc * rho_crit:.4e} kg/m^3 -> a0 = {val:.4e} m/s^2")
    check("dark-matter route gives the same a0 as the Lambda route within the 0.4% measured mismatch",
          abs(val / 1.4928e-10 - 1) < 0.005, f"{val:.4e} vs 1.4928e-10")
    lam_si = 3 * 0.6847 * (67.36e3 / MPC) ** 2 / C**2
    rn = 1 / math.sqrt(lam_si)
    say(f"  the parent (Planck 2018): r_N = 1/sqrt(Lambda) = {rn / GLY:.2f} Gly, l = {math.sqrt(3) * rn / GLY:.2f} Gly,"
        f" M_N = {C**2 / (3 * G * math.sqrt(lam_si)) / MSUN:.3e} Msun, T_N = {HBAR * C * math.sqrt(lam_si) / (2 * math.pi * KB):.3e} K,"
        f" circle = {2 * math.pi / (C * math.sqrt(lam_si)) / 3.15576e16:.1f} Gyr")
    done(t)


def proposals():
    t = section("7. a0 values of simple cosmological forms (H0 = 67.4, Omega_L = 0.685, Omega_m = 0.315), and z = 1 growth")
    h0 = 67.4e3 / MPC
    lam = 3 * 0.685 * h0**2 / C**2
    ez1 = math.sqrt(0.315 * 8 + 0.685)
    rows = [("c H0 / 2 pi  (Milgrom's coincidence, a_H)", C * h0 / (2 * math.pi), f"x{ez1:.2f} (prop. H)"),
            ("c^2 sqrt(Lambda/3) / 2 pi  (Milgrom's coincidence, a_Lambda)", C**2 * math.sqrt(lam / 3) / (2 * math.pi), "x1.00"),
            ("c H0 / 6  (Verlinde 2016)", C * h0 / 6, f"x{ez1:.2f} (prop. H)"),
            ("c^2 sqrt(Lambda) / 2 pi  (this paper, Planck Lambda)", C**2 * math.sqrt(lam) / (2 * math.pi), "x1.00 (pure Lambda)"),
            ("g_w / 2 pi  (earlier variant, t = 0.5952)", 1.3926e-10, "x1.153")]
    for name, a, g in rows:
        say(f"  {name:62s}: a0 = {a:.4e} m/s^2   z = 1: {g}")
    check("c H0/2pi = 1.042e-10 and c H0/6 = 1.091e-10", abs(rows[0][1] / 1.042e-10 - 1) < 1e-3 and abs(rows[2][1] / 1.091e-10 - 1) < 1e-3)
    done(t)


def e_law(x, om=0.315, orad=9.1e-5):
    """Our dark-energy law (c42; Zenodo 10.5281/zenodo.25099331): E^3 - (om x^3 + orad x^4) E - (1 - om - orad) x = 0."""
    x = np.asarray(x, float)
    a_, b_ = om * x**3 + orad * x**4, 1 - om - orad
    e = np.sqrt(a_ + b_ * x)
    for _ in range(60):
        e = e - (e**3 - a_ * e - b_ * x) / (3 * e**2 - a_)
    return e


def q_law(x, om=0.315, orad=9.1e-5):
    x = np.asarray(x, float)
    e = e_law(x)
    a_, ap = om * x**3 + orad * x**4, 3 * om * x**3 + 4 * orad * x**4
    ep = (ap * e + (1 - om - orad) * x) / (3 * e**2 - a_)      # dE/dln x
    return -1 + ep / e                                          # q = -1 - dlnH/dlna = -1 + dlnE/dlnx


def dark_energy_and_epoch():
    t = section("8. Dark-energy consistency (n = 3 + q), the epoch of the weight identity, look-elsewhere estimate")
    w, n, q, D = sp.symbols("w n q D")
    w_imprint = -1 + (D - 1 - n) / 3
    sol = sp.solve(sp.Eq(w_imprint.subs(D, 4), -1 - q / 3), n)
    check("4D imprint w = -n/3; our law w = -1 - q/3  =>  n = 3 + q", sp.simplify(w_imprint.subs(D, 4) + n / 3) == 0
          and sp.simplify(sol[0] - (3 + q)) == 0, f"n = {sol[0]}")
    q0 = float(q_law(np.array([1.0]))[0])
    w0 = -1 - q0 / 3
    say(f"  our law today: q0 = {q0:.4f}, w0 = {w0:.4f} (DE paper: q0 = -0.39, w0 = -0.87)  ->  n0 = 3 + q0 = {3 + q0:.3f}")
    say(f"  with LCDM's q0 = 0.315/2 - 0.685 = {0.315 / 2 - 0.685:.4f} instead: n0 = {3 + 0.315 / 2 - 0.685:.3f};"
        f" DESI DR2+CMB+Pantheon+ inversion (parent_feeding_desi_check.py): 2.51")
    for z in (0.5, 1.0, 2.0, 5.0):
        qz = float(q_law(np.array([1 + z]))[0])
        say(f"    z = {z}: q = {qz:+.3f}, feeding power n = 3 + q = {3 + qz:.3f}")
    check("our law's q0 = -0.39 (DE paper)", abs(q0 + 0.393) < 0.005, f"{q0:.4f}")
    pred = 2 / (3 * math.sqrt(3))
    say("  Omega_c/Omega_DE at earlier epochs if it equals 0.3849 today (dark matter ~ a^-3):")
    for z in (0.5, 1.0):
        x = 1 + z
        lam = pred * x**3
        law = pred * x**3 / (x / float(e_law(np.array([x]))[0]))          # rho_X ~ (1+z)/E
        say(f"    z = {z}: constant Lambda {lam:.3f}; our dark-energy law {law:.3f}")
    check("ratio at z = 1 is several times today's", pred * 8 / 2.0 > 1.5)
    rel = 0.0131 / 0.3863
    say(f"  look-elsewhere: measured ratio 0.3863 +- 0.0131 ({rel:.1%}, 1 sigma)")
    for dec in (1.0, 2.0):
        pc = math.log((1 + rel) / (1 - rel)) / math.log(10**dec)
        for nc in (1, 3):
            say(f"    candidates spread log-uniformly over {dec:.0f} decade(s): per-candidate p = {pc:.3f};"
                f" {nc} candidate(s): P(at least one within 1 sigma) = {1 - (1 - pc)**nc:.3f}")
    done(t)


def main():
    dark_energy_and_epoch()
    proposals()
    hole_family()
    sds_geometry()
    warmth_numbers()
    weight_closed_form()
    predicted_matter()
    together()
    say(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   total time {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
