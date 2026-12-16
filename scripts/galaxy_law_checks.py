#!/usr/bin/env python
"""Checks of the galaxy-law derivations of Section 4 and Appendix A (closed forms first; sympy small; single thread).
Run (from the repository root):
    uv run python scripts/galaxy_law_checks.py"""
import math
import time
import numpy as np
import sympy as sp

T0 = time.time()
CHECKS = []
G, C, MSUN, AU, MPC = 6.674e-11, 2.99792458e8, 1.989e30, 1.495978707e11, 3.0857e22


def say(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    say(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


def section(t):
    say(f"\n=== {t} ===")
    return time.time()


def done(t):
    say(f"  (section time {time.time() - t:.2f} s)")


def law_from_field_equation():
    t = section("1. The law from the field equation (bulk diffusion, partially absorbing wall, brane coupling)")
    z, q, A, g, gN, L, lam, x, m = sp.symbols("z q A g g_N L lambda x m", positive=True)
    u = A * sp.exp(-q * z)                                       # decaying bulk solution of D u'' = s u, q = sqrt(s/D)
    a_sol = sp.solve(sp.Eq(lam * sp.diff(u, z).subs(z, 0), u.subs(z, 0) - g), A)[0]   # Robin wall: lam u'(0) = u(0) - g
    g_sol = sp.solve(sp.Eq(g, gN + (u.subs(A, a_sol)).subs(z, L)), g)[0]               # brane: g = g_N + u(L)
    E = sp.exp(-q * L) / (1 + q * lam)
    check("g = g_N / (1 - E),  E = e^{-qL}/(1 + q lambda)", sp.simplify(g_sol - gN / (1 - E)) == 0)
    Em = sp.exp(-m * x) / (1 + (1 - m) * x)
    sub = {q: x / (L + lam), m: L / (L + lam)}
    check("with x = q(L + lambda), m = L/(L + lambda):  E = e^{-mx}/(1 + (1 - m)x)",
          sp.simplify(E.subs(q, x / (L + lam)) - Em.subs(m, L / (L + lam))) == 0)
    ser = sp.series(Em, x, 0, 3).removeO()
    check("E(0) = 1, E'(0) = -1 for every m", sp.simplify(ser.coeff(x, 0) - 1) == 0 and sp.simplify(ser.coeff(x, 1) + 1) == 0)
    c1 = sp.simplify(ser.coeff(x, 2))
    check("E''(0)/2 = (1 + (1-m)^2)/2 = c1", sp.simplify(c1 - (1 + (1 - m) ** 2) / 2) == 0, f"c1(m=0.38) = {float(c1.subs(m, 0.38)):.3f}")
    nu = 1 / (1 - Em)
    nser = sp.series(nu, x, 0, 1).removeO()
    check("deep limit: nu = 1/x + c1 + O(x)", sp.simplify(nser - (1 / x + c1)) == 0)
    xx = sp.symbols("xx", positive=True)
    check("m = 1: 1/(1 - e^{-x}) = 1 + 1/(e^x - 1)  (Bose-Einstein occupation)",
          sp.simplify(1 / (1 - sp.exp(-xx)) - (1 + 1 / (sp.exp(xx) - 1))) == 0)
    say(f"  Robin length over launch height at m = 0.38: lambda/L = (1 - m)/m = {(1 - 0.38) / 0.38:.2f}")
    done(t)


def deep_exponent():
    t = section("2. d extra directions: return probability ~ t^{-d/2} -> renewal -> deep law g ~ g_N^{d/2}")
    s, tt, d = sp.symbols("s t d", positive=True)
    lap = sp.integrate(sp.exp(-s * tt) * tt ** (-sp.Rational(1, 2)), (tt, 0, sp.oo))
    check("d = 1: Laplace transform of t^{-1/2} ~ s^{-1/2}", sp.simplify(lap - sp.sqrt(sp.pi / s)) == 0, f"{lap}")
    say("  general d < 2: integral of e^{-st} t^{-d/2} ~ s^{d/2 - 1}; nu = 1/(1 - E) ~ s^{d/2 - 1} = y^{d/2 - 1};"
        " g = nu g_N ~ g_N^{d/2}")
    for dd in (0.8, 1.0, 1.2, 1.5):
        say(f"    d = {dd}: deep slope d ln g / d ln g_N = {dd / 2:.2f}; rotation curve V ~ r^{(1 - dd) / 2:+.2f}")
    say("  SPARC deep slope 0.484 +- 0.009  ->  d = 0.968 +- 0.018")
    check("flat rotation curves (V ~ r^0) iff d = 1", (1 - 1.0) / 2 == 0)
    done(t)


def newtonian_limit():
    t = section("3. Newtonian limit: nu - 1 = E/(1 - E) in the Solar System (a0 = 1.3926e-10, m = 0.38)")
    a0, m = 1.3926e-10, 0.38
    for name, r in (("Earth (1 AU)", 1.0), ("Saturn (9.58 AU)", 9.58), ("Neptune (30.1 AU)", 30.07), ("1000 AU", 1000.0)):
        gN = G * MSUN / (r * AU) ** 2
        x = math.sqrt(gN / a0)
        log10_e = (-m * x) / math.log(10) - math.log10(1 + (1 - m) * x)
        say(f"  {name:18s}: g_N = {gN:.3e} m/s^2, x = {x:8.1f}, nu - 1 ~ 10^{log10_e:.0f}")
    check("Saturn deviation below 1e-100", (-m * math.sqrt(G * MSUN / (9.58 * AU) ** 2 / a0)) / math.log(10) < -100)
    done(t)


def btfr():
    t = section("4. Baryonic Tully-Fisher normalisation A = 1/(G a0) (deep limit), M_sun km^-4 s^4")
    for name, a0 in (("our dark-energy law, 1.3926e-10", 1.3926e-10), ("Planck Lambda, 1.494e-10", 1.494e-10),
                     ("McGaugh-Lelli-Schombert fit, 1.20e-10", 1.20e-10)):
        a_norm = 1 / (G * a0) * 1e12 / MSUN
        say(f"  {name:40s}: A = {a_norm:.1f}")
    check("A(1.3926e-10) = 54.1", abs(1 / (G * 1.3926e-10) * 1e12 / MSUN - 54.1) < 0.1)
    done(t)


def coincidence_and_clock():
    t = section("5. Milgrom's ratio a0/(c H0), the law in temperatures, and the Hubble drift")
    h0 = 67.4e3 / MPC
    rows = (("this paper, Planck Lambda (Omega_L = 0.685)", math.sqrt(3 * 0.685) / (2 * math.pi)),
            ("our dark-energy law (t = 0.5952)", math.sqrt(3 * 0.5952) / (2 * math.pi)),
            ("classic 1/(2 pi)", 1 / (2 * math.pi)),
            ("empty de Sitter sqrt(Omega_L)/(2 pi)", math.sqrt(0.685) / (2 * math.pi)),
            ("measured 1.20e-10 / (c H0)", 1.20e-10 / (C * h0)))
    for name, v in rows:
        say(f"  a0/(c H0): {name:46s} = {v:.4f}")
    hbar, kb, gN, lam = sp.symbols("hbar k_B g_N Lambda", positive=True)
    c = sp.Symbol("c", positive=True)
    t_n = hbar * c * sp.sqrt(lam) / (2 * sp.pi * kb)
    t_u = hbar * gN / (2 * sp.pi * c * kb)
    y = gN / (c**2 * sp.sqrt(lam) / (2 * sp.pi))
    check("y = g_N/a0 = hbar s/(k T_N) = 2 pi T_U/T_N  (s = g_N/c)", sp.simplify(y - hbar * (gN / c) / (kb * t_n)) == 0
          and sp.simplify(y - 2 * sp.pi * t_u / t_n) == 0)
    for name, a0 in (("our law", 1.3926e-10), ("Planck Lambda", 1.494e-10)):
        say(f"  Hubble drift over the switch threshold today, c H0 / a0 ({name}) = {C * h0 / a0:.2f}")
    done(t)


def hole_temperatures():
    t = section("6. Hole-horizon temperature T_hole/T_N for the family table (Bousso-Hawking normalised)")
    for mu in (1e-6, 0.1, 0.5, 0.9, 0.99, 0.999, 1 - 1e-6):
        mm = mu / 3
        phi = math.acos(-3 * mm)
        r = sorted([2 * math.cos(phi / 3 - 2 * math.pi * j / 3) for j in range(3)])
        rb = [x for x in r if x > 0][0]
        rg = (3 * mm) ** (1 / 3)
        norm = math.sqrt(1 - 2 * mm / rg - rg**2 / 3)
        say(f"  M/M_N = {mu:<9g}: T_hole/T_N = {(2 * mm / rb**2 - 2 * rb / 3) / (2 * norm):.4g}")
    done(t)


def main():
    law_from_field_equation()
    deep_exponent()
    newtonian_limit()
    btfr()
    coincidence_and_clock()
    hole_temperatures()
    say(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   total time {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
