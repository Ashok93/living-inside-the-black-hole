#!/usr/bin/env python
"""Neutrinos and baryons from the flush (2026-12-16).
The flush fixes the ordinary-matter share exactly; ordinary matter = baryons + neutrinos, so
    sum m_nu = 93.14 eV x (Omega_ord h^2 - omega_b),   Omega_ord = 2/(29 + 6 sqrt3)   (the pie).
Sharp route: the pie's exact Omega_m = (2 + 6 sqrt3)/(29 + 6 sqrt3) with the CMB's Omega_m h^3 fixes h to 0.1 %.
Flip: with the lightest neutrino massless, sum m_nu = sqrt(dm21) + sqrt(dm31), and the same subtraction predicts omega_b.
Run (from the repository root):
    uv run python scripts/neutrinos_from_flush.py
Inputs (MEASURED, read from the papers):
  Planck 2018 VI (A&A 641, A6), eq. (12) and Table 2: Omega_m h^3 = 0.09633 +- 0.00030 (TT,TE,EE+lowE+lensing), 0.09635 +- 0.00030
    (+BAO); omega_b = 0.02237 +- 0.00015 and 0.02242 +- 0.00014; omega_c = 0.1200 +- 0.0012 and 0.11933 +- 0.00091 (base fits with
    sum m_nu = 0.06 eV).
  DESI DR2 (PRD 112, 083515), eq. (14): BBN omega_b = 0.02218 +- 0.00055.
  NuFIT 5.0 (JHEP 09 (2020) 178): dm21^2 = 7.42e-5, dm31^2 = +2.517e-3 (NO), dm32^2 = -2.498e-3 eV^2 (IO)."""
import math
import time

T0 = time.time()
CHECKS = []
R3 = math.sqrt(3.0)
DEN = 29 + 6 * R3
OM, OORD = (2 + 6 * R3) / DEN, 2 / DEN
EV = 93.14
DM21, DM31, DM32_IO = 7.42e-5, 2.517e-3, 2.498e-3
DATA = {"Planck 2018": dict(x=0.09633, sx=0.00030, wb=0.02237, sb=0.00015, wc=0.1200, sc=0.0012),
        "Planck 2018 + BAO": dict(x=0.09635, sx=0.00030, wb=0.02242, sb=0.00014, wc=0.11933, sc=0.00091)}
BBN = (0.02218, 0.00055)


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


def sum_no(m1):
    return m1 + math.sqrt(m1 ** 2 + DM21) + math.sqrt(m1 ** 2 + DM31)


def phi(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def lightest_no(S):
    if S <= sum_no(0):
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if sum_no(mid) < S else (lo, mid)
    return 0.5 * (lo + hi)


def main():
    NO = sum_no(0.0)
    IO = math.sqrt(DM32_IO) + math.sqrt(DM32_IO - DM21)
    print("=== 1. The pie and the oscillation floors ===")
    print(f"  Omega_m = (2 + 6 sqrt3)/(29 + 6 sqrt3) = {OM:.5f};  Omega_ord = 2/(29 + 6 sqrt3) = {OORD:.6f}")
    print(f"  floors: normal ordering sqrt(dm21) + sqrt(dm31) = {NO:.4f} eV; inverted {IO:.4f} eV")

    print("\n=== 2. Direct subtraction with the measured omega_c (no Omega_m h^3) ===")
    R = 1 / (3 * R3)
    for name, d in DATA.items():
        wn = d["wc"] * R - d["wb"]
        print(f"  {name:18s}: sum m_nu = 93.14 eV x (omega_c/(3 sqrt3) - omega_b) = {wn * EV:.3f} eV (see ordinary_matter_check.py for errors)")

    print("\n=== 3. Sharp route: h from Omega_m h^3 and the pie's Omega_m; sum m_nu = 93.14 eV (Omega_ord h^2 - omega_b) ===")
    res = {}
    for name, d in DATA.items():
        h = (d["x"] / OM) ** (1 / 3)
        sh = h * d["sx"] / d["x"] / 3
        word = OORD * h * h
        sword = word * 2 * sh / h
        S = EV * (word - d["wb"])
        s = EV * math.hypot(sword, d["sb"])
        s_lo, s_hi = EV * abs(d["sb"] - sword), EV * (d["sb"] + sword)
        p_io = 1 - phi((IO - S) / s)
        p_no = 1 - phi((NO - S) / s)
        m1 = lightest_no(S)
        res[name] = (h, sh, word, sword, S, s)
        print(f"  {name}: h = {h:.4f} +- {sh:.4f} ({sh / h:.2%}); Omega_ord h^2 = {word:.6f} +- {sword:.6f} ({sword / word:.2%})")
        print(f"     sum m_nu = {S:.4f} +- {s:.4f} eV (omega_b-Omega_m h^3 correlation range +-{s_lo:.4f} to +-{s_hi:.4f});"
              f" 95%: {S - 1.96 * s:.3f}-{S + 1.96 * s:.3f}")
        print(f"     P(sum >= NO floor) = {p_no:.2f}; P(sum >= IO floor {IO:.4f}) = {p_io:.3f}; lightest neutrino (NO) = {m1 * 1e3:.1f} meV")
    S_p = res["Planck 2018"][4]
    check("Planck: sum m_nu = 0.065 +- 0.015 eV", abs(S_p - 0.0648) < 0.0005 and abs(res["Planck 2018"][5] - 0.0147) < 0.0005)

    print("\n=== 4. The flip: lightest neutrino massless -> sum m_nu = floor; predicted omega_b = Omega_ord h^2 - floor/93.14 ===")
    wnu = NO / EV
    print(f"  sum m_nu = {NO:.4f} eV, omega_nu = {wnu:.6f}")
    rows = [("Planck 2018", "Planck 2018", DATA["Planck 2018"]["wb"], DATA["Planck 2018"]["sb"]),
            ("Planck 2018 + BAO", "Planck 2018 + BAO", DATA["Planck 2018 + BAO"]["wb"], DATA["Planck 2018 + BAO"]["sb"]),
            ("BBN (DESI DR2 prior), with Planck+BAO h", "Planck 2018 + BAO", BBN[0], BBN[1])]
    for lab, hset, wb, sb in rows:
        word, sword = res[hset][2], res[hset][3]
        pred = word - wnu
        pull = (pred - wb) / math.hypot(sb, sword)
        print(f"  {lab:40s}: predicted omega_b = {pred:.5f} +- {sword:.5f} ({sword / pred:.1%}) | measured {wb:.5f} +- {sb:.5f}"
              f" | pull {pull:+.2f} sigma")
    check("flip with Planck+BAO h: omega_b = 0.02244", abs(res["Planck 2018 + BAO"][2] - wnu - 0.02244) < 0.000005)
    print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   [{time.time() - T0:.2f} s]")


if __name__ == "__main__":
    main()
