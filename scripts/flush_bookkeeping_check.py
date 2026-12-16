#!/usr/bin/env python
"""The flush: the closed forms the paper uses (2026-12-16; simplified version).
P5: our ordinary matter is one throat-full of the weight (the largest hole's horizon, radius r_N = ell/sqrt3, filled at the
weight's density). Checks: the Misner-Sharp count of evenly spread matter (k = +1, 0, -1), the throat-full M_N/(3 sqrt3), the pie,
Omega_m, the one-line form and the balance density. Exact (sympy).
Run (from the repository root):
    uv run python scripts/flush_bookkeeping_check.py
Units G = c = 1."""
import time
import sympy as sp

T0 = time.time()
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


print("=== 1. Misner-Sharp mass of evenly spread matter in FRW, k = +1, 0, -1: m = (R/2G)(1 - grad R . grad R) ===")
chi, G, rho, a, adot = sp.symbols('chi G rho a adot', real=True)
for kk, S in [(1, sp.sin(chi)), (0, chi), (-1, sp.sinh(chi))]:
    R = a * S
    gradR2 = -(adot * S)**2 + sp.diff(S, chi)**2          # g^tt = -1, g^chichi = 1/a^2
    m = R / (2 * G) * (1 - gradR2)
    m = m.subs(adot**2, sp.Rational(8, 3) * sp.pi * G * rho * a**2 - kk)
    diff = sp.simplify(sp.expand(m - sp.Rational(4, 3) * sp.pi * rho * R**3))
    print('  k=%2d  m - (4pi/3) rho R^3 =' % kk, diff)
    check(f"k = {kk:+d}: Misner-Sharp mass = (4 pi/3) rho R^3 exactly", diff == 0)

print("\n=== 2. One throat-full of the weight (Lambda = 1): r_N = 1, ell = sqrt3, M_N = 1/3 ===")
Lam = sp.Integer(1)
rN, ell, MN = 1 / sp.sqrt(Lam), sp.sqrt(3 / Lam), 1 / (3 * sp.sqrt(Lam))
rhoL = Lam / (8 * sp.pi)
rho_w = MN / (sp.Rational(4, 3) * sp.pi * ell**3)              # the weight's density
throat = sp.Rational(4, 3) * sp.pi * rho_w * rN**3            # P5: the throat filled at the weight's density
print('  throat-full / M_N =', sp.nsimplify(throat / MN), float(throat / MN))
check("throat-full = M_N (r_N/ell)^3 = M_N/(3 sqrt3)", sp.simplify(throat / MN - 1 / (3 * sp.sqrt(3))) == 0, f"{float(throat / MN):.5f}")

print("\n=== 3. The pie, Omega_m, the one-line form and the balance density ===")
s3 = sp.sqrt(3)
x_c = 2 / (3 * s3)                                            # Omega_c / Omega_Lambda  (the weight)
x_o = x_c / (3 * s3)                                          # Omega_ord / Omega_Lambda (weight x flush)
tot = 1 + x_c + x_o
OL, Oc, Oo = 1 / tot, x_c / tot, x_o / tot
pie = [sp.nsimplify(v * 27 / OL) for v in (OL, Oc, Oo)]
print(f"  pie DE : DM : ordinary = {pie[0]} : {pie[1]} : {pie[2]}  =  {float(OL):.4f} / {float(Oc):.4f} / {float(Oo):.4f}")
check("pie = 27 : 6 sqrt3 : 2", sp.simplify(pie[1] - 6 * s3) == 0 and sp.simplify(pie[2] - 2) == 0)
Om = sp.simplify(Oc + Oo)
print(f"  Omega_m = (2 + 6 sqrt3)/(29 + 6 sqrt3) = {float(Om):.5f}")
check("Omega_m = (2 + 6 sqrt3)/(29 + 6 sqrt3)", sp.simplify(Om - (2 + 6 * s3) / (29 + 6 * s3)) == 0)
check("one-line form Omega_c^2 = 2 Omega_ord Omega_Lambda", sp.simplify(Oc**2 - 2 * Oo * OL) == 0)
rho_hole = MN / (sp.Rational(4, 3) * sp.pi * rN**3)
r_bal = sp.symbols('r', positive=True)
rho_b = sp.solve(sp.Eq(-sp.Rational(4, 3) * sp.pi * rho * r_bal + Lam * r_bal / 3, 0), rho)[0]   # pull = push (G = c = 1)
print(f"  balance density / rho_Lambda = {sp.nsimplify(rho_b / rhoL)};  largest hole's mean density inside r_N / rho_Lambda = "
      f"{sp.nsimplify(rho_hole / rhoL)}")
check("balance density = 2 rho_Lambda = mean density of the largest hole inside r_N",
      sp.simplify(rho_b / rhoL - 2) == 0 and sp.simplify(rho_hole / rhoL - 2) == 0)
print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   [{time.time() - T0:.2f} s]")
