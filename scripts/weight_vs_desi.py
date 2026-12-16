# The weight against DESI DR2 (Table 5 of arXiv:2503.14738, quoted verbatim): does Omega_c/Omega_DE = 2/(3 sqrt3)?
# Run: uv run python scripts/weight_vs_desi.py
# Omega_c = Omega_m - Omega_b - Omega_nu, Omega_b = omega_b/h^2 (Planck omega_b), Omega_nu for 0.06 eV.
import numpy as np, time
t0 = time.time()
pred, wb, wnu = 2/(3*np.sqrt(3)), 0.02237, 0.000645
rows = [("Planck18 alone, LCDM",            0.3153, 0.0073, 67.36),
        ("LCDM DESI+CMB",                   0.3027, 0.0036, 68.17),
        ("w0wa DESI+CMB",                   0.353,  0.021,  63.6),
        ("w0wa DESI+CMB+Pantheon+",         0.3114, 0.0057, 67.51),
        ("w0wa DESI+CMB+Union3",            0.3275, 0.0086, 65.91),
        ("w0wa DESI+CMB+DESY5",             0.3191, 0.0056, 66.74)]
for name, Om, s, H0 in rows:
    h2 = (H0/100)**2; Ob, Onu = wb/h2, wnu/h2
    Om_pred = (pred + Ob + Onu)/(1 + pred)
    r = (Om - Ob - Onu)/(1 - Om)
    print(f"{name:28s} Omega_m meas {Om:.4f}+-{s:.4f}  ours {Om_pred:.4f}  pull {(Om_pred-Om)/s:+.2f} sigma"
          f"   | dark matter/dark energy meas {r:.4f} vs {pred:.4f}")
print(f"[{time.time()-t0:.3f}s]")
