#!/usr/bin/env python
"""The flush against the data: Omega_ord/Omega_c = (r_N/ell)^3 = 1/(3 sqrt3) and the cosmic pie 27 : 6 sqrt3 : 2 (2026-12-16).
Ordinary matter = Standard Model matter = baryons + neutrinos (photons negligible today), the counterpart of the parent's weight
(cold dark matter).
Run (from the repository root):
    uv run python scripts/ordinary_matter_check.py
Inputs (MEASURED, read from the papers):
  Planck 2018 VI (A&A 641, A6), Table 2: TT,TE,EE+lowE+lensing: omega_b 0.02237 +- 0.00015, omega_c 0.1200 +- 0.0012,
    H0 67.36, Omega_Lambda 0.6847 +- 0.0073, Omega_m 0.3153 +- 0.0073; +BAO: 0.02242 +- 0.00014, 0.11933 +- 0.00091, H0 67.66,
    Omega_Lambda 0.6889 +- 0.0056, Omega_m 0.3111 +- 0.0056. Base model: sum m_nu = 0.06 eV, omega_nu = sum/93.14 eV.
    Planck+BAO curvature (abstract): Omega_K = 0.001 +- 0.002.
  omega_b-omega_c correlation of the Planck 2018 chains: CosmoMC covariance file
    planck_covmats/base_TTTEEE_lensing_lowE_lowl_plikHM.covmat (SHA-256 2b8ee429...a8a163): var_b 2.1238517e-08,
    cov_bc -9.0296572e-08, var_c 1.3879427e-06 -> rho = -0.526 (used for both data sets).
  NuFIT 5.0 (Esteban et al. 2020, JHEP 09, 178), NO: dm21^2 = 7.42e-5, dm31^2 = 2.517e-3 eV^2; IO: dm32^2 = -2.498e-3 eV^2.
  DESI DR2 (PRD 112, 083515), abstract: sum m_nu < 0.064 eV (95%, DESI+CMB, LCDM), < 0.16 eV (w0wa); Omega_m of the fits from
    its Table 5 (as in the paper's Table of DESI fits)."""
import math
import time

T0 = time.time()
CHECKS = []
S3 = math.sqrt(3.0)
R = 1 / (3 * S3)                      # flush: Omega_ord / Omega_c = (r_N/ell)^3
W = 2 / (3 * S3)                      # weight: Omega_c / Omega_DE
EV_PER_OMEGA = 93.14                  # sum m_nu [eV] = 93.14 eV * omega_nu
MNU = 0.06
COV = dict(var_b=2.1238517e-08, cov_bc=-9.0296572e-08, var_c=1.3879427e-06)
RHO = COV["cov_bc"] / math.sqrt(COV["var_b"] * COV["var_c"])
DATA = [dict(name="Planck 2018", wb=0.02237, sb=0.00015, wc=0.1200, sc=0.0012, H0=67.36, OL=0.6847, sOL=0.0073, Om=0.3153, sOm=0.0073),
        dict(name="Planck 2018 + BAO", wb=0.02242, sb=0.00014, wc=0.11933, sc=0.00091, H0=67.66, OL=0.6889, sOL=0.0056, Om=0.3111,
             sOm=0.0056)]
DESI = [("DESI+CMB, LCDM", 0.3027, 0.0036), ("DESI+CMB, w0wa", 0.353, 0.021), ("DESI+CMB+Pantheon+, w0wa", 0.3114, 0.0057),
        ("DESI+CMB+Union3, w0wa", 0.3275, 0.0086), ("DESI+CMB+DESY5, w0wa", 0.3191, 0.0056)]


def check(name, ok, detail=""):
    CHECKS.append(bool(ok))
    print(f"  [{'OK' if ok else 'FAIL'}] {name}  {detail}")


def ratio_err(num, s_num, den, s_den, rho):
    """Error of num/den with correlation rho between num and den."""
    q = num / den
    rel2 = (s_num / num) ** 2 + (s_den / den) ** 2 - 2 * rho * (s_num / num) * (s_den / den)
    return q, q * math.sqrt(rel2)


def main():
    print("=== 1. The flush and the pie (closed forms) ===")
    tot = 27 + 6 * S3 + 2
    pie = (27 / tot, 6 * S3 / tot, 2 / tot)
    print(f"  Omega_ord/Omega_c = (r_N/ell)^3 = 1/(3 sqrt3) = {R:.5f}   (Omega_c/Omega_ord = 3 sqrt3 = {3 * S3:.4f})")
    print(f"  pie DE : DM : ord = 27 : 6 sqrt3 : 2 = {pie[0]:.4f} / {pie[1]:.4f} / {pie[2]:.4f};  Omega_m = {pie[1] + pie[2]:.5f}")
    check("pie shares: DM/DE = 2/(3 sqrt3), ord/DM = 1/(3 sqrt3), sum 1", abs(pie[1] / pie[0] - W) < 1e-12
          and abs(pie[2] / pie[1] - R) < 1e-12 and abs(sum(pie) - 1) < 1e-12)
    print(f"  omega_b-omega_c correlation (Planck 2018 chains, CosmoMC covmat): rho = {RHO:.3f}")

    print("\n=== 2. Omega_ord/Omega_c against Planck (predicted 0.19245) ===")
    wnu = MNU / EV_PER_OMEGA
    print(f"  omega_nu = 0.06 eV / 93.14 eV = {wnu:.6f}")
    res = {}
    for d in DATA:
        for lab, num in (("baryons alone", d["wb"]), ("SM matter (b + nu)", d["wb"] + wnu)):
            qu, su = ratio_err(num, d["sb"], d["wc"], d["sc"], 0.0)
            qc, sc = ratio_err(num, d["sb"], d["wc"], d["sc"], RHO)
            res[(d["name"], lab)] = (qc, sc)
            print(f"  {d['name']:18s} {lab:20s}: {qc:.4f} +- {sc:.4f} (with rho; {sc / qc:.1%}) pull {(R - qc) / sc:+.2f} sigma"
                  f"  | uncorrelated +- {su:.4f}, pull {(R - qu) / su:+.2f} sigma")
    qp, sp_ = res[("Planck 2018", "SM matter (b + nu)")]
    check("Planck, SM matter within 0.5 sigma of 1/(3 sqrt3)", abs(R - qp) / sp_ < 0.5, f"{(R - qp) / sp_:+.2f}")
    print("  neutrino-mass dependence (the Planck base fits fix sum m_nu = 0.06 eV; omega_b, omega_c kept):")
    for mnu in (0.06, 0.10):
        for d in DATA:
            q, s = ratio_err(d["wb"] + mnu / EV_PER_OMEGA, d["sb"], d["wc"], d["sc"], RHO)
            print(f"    sum m_nu = {mnu:.2f} eV, {d['name']:18s}: {q:.4f} +- {s:.4f}, pull {(R - q) / s:+.2f} sigma")

    print("\n=== 3. Neutrino-mass sum at which the ratio is met exactly: omega_nu = omega_c/(3 sqrt3) - omega_b ===")
    for d in DATA:
        wn = d["wc"] * R - d["wb"]
        var = (d["sc"] * R) ** 2 + d["sb"] ** 2 - 2 * R * RHO * d["sb"] * d["sc"]
        var0 = (d["sc"] * R) ** 2 + d["sb"] ** 2
        print(f"  {d['name']:18s}: sum m_nu = {wn * EV_PER_OMEGA:.3f} +- {math.sqrt(var) * EV_PER_OMEGA:.3f} eV (with rho)"
              f"  | uncorrelated +- {math.sqrt(var0) * EV_PER_OMEGA:.3f} eV")
    no = math.sqrt(7.42e-5) + math.sqrt(2.517e-3)
    m2 = math.sqrt(2.498e-3)
    io = m2 + math.sqrt(m2 ** 2 - 7.42e-5)
    print(f"  oscillation minimum (NuFIT 5.0): normal ordering {no:.4f} eV, inverted {io:.4f} eV")
    print("  DESI DR2 + CMB (95%): sum m_nu < 0.064 eV (LCDM), < 0.16 eV (w0wa)")

    print("\n=== 4. The pie against Planck 2018 (Omega_i = omega_i/h^2; Omega_ord = (omega_b + omega_nu)/h^2) ===")
    for d in DATA:
        h2 = (d["H0"] / 100) ** 2
        Oc, Oo = d["wc"] / h2, (d["wb"] + wnu) / h2
        print(f"  {d['name']:18s}: DE {d['OL']:.4f} +- {d['sOL']:.4f} (pie {pie[0]:.4f}, pull {(pie[0] - d['OL']) / d['sOL']:+.2f});"
              f" DM {Oc:.4f} (pie {pie[1]:.4f}); ord {Oo:.4f} (pie {pie[2]:.4f});"
              f" Omega_m {d['Om']:.4f} +- {d['sOm']:.4f} (pie {pie[1] + pie[2]:.4f}, pull {(pie[1] + pie[2] - d['Om']) / d['sOm']:+.2f})")
    d = DATA[0]
    h2 = (d["H0"] / 100) ** 2
    old = (W + (d["wb"] + wnu) / h2) / (1 + W)
    print(f"  Omega_m from the weight with Planck's omega_b and h (the earlier route): {old:.5f}; from the pie alone: {pie[1] + pie[2]:.5f}")
    check("both routes give Omega_m = 0.3146", round(old, 4) == 0.3146 and round(pie[1] + pie[2], 4) == 0.3146)
    print("  pie Omega_m = 0.3146 against DESI DR2 fits:")
    for lab, om, s in DESI:
        print(f"    {lab:26s} {om:.4f} +- {s:.4f}: pull {(pie[1] + pie[2] - om) / s:+.2f} sigma")
    print("  flatness: Planck 2018 + BAO, Omega_K = 0.001 +- 0.002")

    print("\n=== 5. Masses inside ell and r_N (Planck 2018), and the one-line form ===")
    Oc, Oo, OL = d["wc"] / h2, (d["wb"] + wnu) / h2, d["OL"]
    dm_ell = (Oc / OL) / W
    all_ell = ((Oc + Oo) / OL) / W
    print(f"  dark matter inside ell / M_N = {dm_ell:.4f} (the weight identity)")
    print(f"  all matter inside ell / M_N = {all_ell:.4f};  predicted (1 + 1/(3 sqrt3)) x {dm_ell:.4f} = {(1 + R) * dm_ell:.4f}")
    for dd in DATA:
        hh = (dd["H0"] / 100) ** 2
        print(f"  {dd['name']:18s}: ordinary inside ell / dark matter inside r_N = {(dd['wb'] + wnu) / dd['wc'] * 3 * S3:.4f}")
    print(f"  Omega_c^2 / (2 Omega_ord Omega_Lambda) = {Oc ** 2 / (2 * Oo * OL):.4f}  (pie: 1 exactly)")
    check("all matter inside ell: 1.196 measured", abs(all_ell - 1.196) < 0.0005, f"{all_ell:.4f}")

    print("\n=== 6. Look-elsewhere (same method as the weight: log-uniform candidates over 1 or 2 decades, P(at least one within 1 sigma)) ===")
    targets = {"baryons alone": res[("Planck 2018", "baryons alone")], "SM matter": res[("Planck 2018", "SM matter (b + nu)")]}
    for lab, (q, s) in targets.items():
        print(f"  target {lab:14s}: {q:.4f} +- {s:.4f} ({s / q:.1%})")

    def p_hit(rel, dec):
        return math.log((1 + rel) / (1 - rel)) / math.log(10 ** dec)

    sets = {
        "(a) counts considered when the share was identified (one target: SM matter)":
            ([("throat-full (r_N/ell)^3", R), ("throat-full subtracted from the weight 1/(3 sqrt3 - 1)", 1 / (3 * S3 - 1)),
              ("throat-full inside a static throat, radius r_N/sqrt(1 + 2/(3 sqrt3)): (R_t/ell)^3", (1 / (S3 * math.sqrt(1 + W))) ** 3)], ["SM matter"]),
        "(b) wider set a sceptic may count (two targets: baryons alone, SM matter)":
            ([("power 1: r_N/ell", 1 / S3), ("power 2: (r_N/ell)^2 (also the throat area over the ell-sphere area)", 1 / 3),
              ("power 3: (r_N/ell)^3", R), ("weight's compactness 2GM_N/(c^2 ell)", W),
              ("dark energy's density over the hole's mean density inside r_N, rho_L/(2 rho_L)", 0.5),
              ("area count: both Nariai horizons over the de Sitter horizon, 2 (r_N/ell)^2", 2 / 3)], ["baryons alone", "SM matter"]),
    }
    for name, (cands, tg) in sets.items():
        print(f"  {name}:")
        for lab, v in cands:
            print(f"     candidate {v:.4f}  {lab}")
        n = len(cands) * len(tg)
        for dec in (1.0, 2.0):
            miss = 1.0
            for t in tg:
                q, s = targets[t]
                miss *= (1 - p_hit(s / q, dec)) ** len(cands)
            print(f"     {len(cands)} candidates x {len(tg)} target(s) = {n} trials, {dec:.0f} decade(s): P(at least one within 1 sigma) = {1 - miss:.3f}")

    print("\n=== 7. Verlinde 2016, eq. (7.51): Omega_D^2 = (4/3) Omega_B, with the measured Omega_D (Planck 2018) ===")
    OD = DATA[0]["wc"] / h2
    print(f"  Omega_D = {OD:.4f}: Omega_B/Omega_D = 3 Omega_D/4 = {0.75 * OD:.4f};  the flush: 1/(3 sqrt3) = {R:.5f};"
          f" measured (SM matter) {qp:.4f} +- {sp_:.4f}")
    print(f"\nCHECKS: {sum(CHECKS)}/{len(CHECKS)} OK   [{time.time() - T0:.2f} s]")


if __name__ == "__main__":
    main()
