#!/usr/bin/env python
"""The feeding ahead: if everything the parent ever eats sums to M_N, dark energy must fade .
Numerics: (1) the future feeding integral is done in ln a on split intervals; a single quad over a in [1, 1e5] misses the
narrow future peak of the DESI w0wa histories and returns ~1e-82, hence its spurious "100% of max"; (2) our law's slowly
converging tail beyond a = 1e5 is added in closed form (late times: q -> -2/3, rho_DE ∝ a^(-2/3), integrand in ln a ∝ a^(-1/3)).
Picture: the parent's feeding rate is our dark energy (P2); summed over ALL time it equals M_N (the parent
cannot exceed the largest hole). Today m0 = F(t0)/F(inf). P3 then predicts Omega_c/Omega_DE = 0.3849 m0.
Run (from the repository root):
    uv run python scripts/parent_asymptotic_check.py
Inputs (MEASURED): Planck 2018 Omega_c/Omega_Lambda = 0.3863 +- 0.0131 (Table 2 of Planck 2018 VI, as in Sec. 6); H0 = 67.36;
DESI DR2 w0wa fits (Table 5 of arXiv:2503.14738) as in parent_feeding_time_check.py."""
import time
import numpy as np
from scipy.integrate import quad, solve_ivp

T0 = time.time()
CHECKS = []
RATIO, S_RATIO, PRED = 0.3863, 0.0131, 2 / (3 * np.sqrt(3))
HUBBLE_GYR = 977.792 / 67.36          # 1/H0 in Gyr
AMAX = 1e5


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}", flush=True)


def ourlaw(Om=0.3153):
    def rhs(lna, y):
        a = np.exp(lna); m = Om * a**-3; x = y[0]; E2 = m + x
        return [x * (-1 + 1.5 * m / E2) / (1 + 0.5 * x / E2)]
    lo = solve_ivp(rhs, [0, np.log(1e-8)], [1 - Om], dense_output=True, rtol=1e-11, atol=1e-16)
    hi = solve_ivp(rhs, [0, np.log(AMAX)], [1 - Om], dense_output=True, rtol=1e-11, atol=1e-20)
    return Om, (lambda a: (lo if a <= 1 else hi).sol(np.log(a))[0]), True


def cpl(Om, w0, wa):
    return Om, (lambda a: (1 - Om) * a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))), False


def integ(g, lo, hi, n):
    e = np.linspace(lo, hi, n + 1)
    return sum(quad(g, e[i], e[i + 1], limit=200, epsabs=1e-15, epsrel=1e-11)[0] for i in range(n))


def run(name, mod):
    Om, x, power_tail = mod
    g = lambda u: x(np.exp(u)) / np.sqrt(Om * np.exp(-3 * u) + x(np.exp(u)))     # d F / d ln a = rho_DE dt / d ln a
    past = integ(g, np.log(1e-8), 0.0, 40)
    fut = integ(g, 0.0, np.log(AMAX), 120)
    tail = 3 * g(np.log(AMAX)) if power_tail else 0.0                            # ∫_{AMAX}^inf, integrand ∝ e^(-u/3)
    if power_tail:      # check the late-time exponent the closed-form tail assumes
        slope = (np.log(g(np.log(AMAX))) - np.log(g(np.log(AMAX / 10)))) / np.log(10)
        check(f"{name}: late-time integrand slope -1/3 (closed-form tail valid)", abs(slope + 1 / 3) < 1e-3, f"{slope:.5f}")
    m0 = past / (past + fut + tail)
    left_rate = (1 / m0 - 1) * past / (1 - Om) * HUBBLE_GYR          # years of today's feeding rate the future feeding equals
    print(f"  {name:22s} today {m0 * 100:6.2f}% of the maximum (future feeding = {fut / past + tail / past:.2f} x the past;"
          f" closed-form tail {tail / (past + fut + tail) * 100:.2f}% of the total) | weight 0.3849 x m0 = {PRED * m0:.4f}"
          f" (Planck {RATIO} +- {S_RATIO}) | ends at {1 / m0:.2f} x today's mass")
    return m0, past, past / (past + fut)


def main():
    print("=== 1. Known case: constant dark energy never stops feeding ===")
    Om = 0.3153
    g = lambda u: (1 - Om) / np.sqrt(Om * np.exp(-3 * u) + 1 - Om)
    f1, f2 = integ(g, 0.0, np.log(1e3), 40), integ(g, 0.0, np.log(1e6), 80)
    check("constant Lambda: future feeding grows without bound (∝ ln a)", f2 > 1.9 * f1, f"to a=1e3: {f1:.2f}, to a=1e6: {f2:.2f}")
    print("\n=== 2. If everything the parent ever eats sums to M_N: the parent's fraction today, m0 ===")
    m_our, past_our, m_our_notail = run("our dark-energy law", ourlaw())
    m_pp, _, _ = run("DESI+CMB+Pantheon+", cpl(0.3114, -0.838, -0.62))
    m_d5, _, _ = run("DESI+CMB+DESY5", cpl(0.3191, -0.752, -0.86))
    m_u3, _, _ = run("DESI+CMB+Union3", cpl(0.3275, -0.667, -1.09))
    check("single-quad value for our law (20.44% at AMAX = 1e5, no tail) recovered without the tail",
          abs(m_our_notail - 0.2044) < 5e-4, f"{m_our_notail * 100:.2f}%")
    print("  (a single quad's 100.00% for the three DESI fits is a quadrature miss: quad over a in [1, 1e5] returns ~1e-82)")

    print("\n=== 3. What Planck's measured ratio allows: 0.3849 m0 >= 0.3863 - k sigma ===")
    for k in (1, 2):
        m0min = (RATIO - k * S_RATIO) / PRED
        print(f"  {k} sigma: m0 >= {m0min:.4f}  ({m0min * 100:.1f}% grown); future feeding <= {(1 / m0min - 1) * 100:.1f}% of all"
              f" past feeding; at today's rate (constant-Lambda past, t0 = {0.9507 * HUBBLE_GYR:.2f} Gyr) that is used up in"
              f" {(1 / m0min - 1) * 0.9507 * HUBBLE_GYR:.2f} Gyr; with our law's past "
              f"{(1 / m0min - 1) * past_our / (1 - 0.3153) * HUBBLE_GYR:.2f} Gyr")
    m1, m2 = (RATIO - S_RATIO) / PRED, (RATIO - 2 * S_RATIO) / PRED
    check("1 sigma / 2 sigma bounds: 0.970 / 0.936", abs(m1 - 0.9696) < 5e-4 and abs(m2 - 0.9356) < 5e-4, f"{m1:.4f} / {m2:.4f}")
    check("every measured history, continued unchanged, overfeeds the parent (m0 < 0.936)", max(m_our, m_pp, m_d5, m_u3) < m2)
    print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   [{time.time() - T0:.1f} s]")


if __name__ == "__main__":
    main()
