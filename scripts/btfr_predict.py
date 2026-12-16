"""Stage 1: predicted rotation curves and V_flat from the baryons ALONE (prediction written before the comparison).
Reads only baryon columns: R, V_gas, V_disk, V_bul (mass models); D, f_D, Inc, L36, M_HI, R_HI, Q (Table 1); Name, log M_b,
e_log M_b (Lelli 2019). Observed-velocity columns are never stored.
Run through scripts/btfr_headline.py (which sets a0 and the data folder).
Outputs: btfr_pred_curves.csv, btfr_pred_vflat.csv (written before the comparison stage).
"""
import csv, math
import numpy as np

KPC = 3.0857e19
A0 = {67.4: 1.3926e-10, 70.0: 1.4464e-10, 73.0: 1.5083e-10}
UD, UB = 0.5, 0.7

def floats(tok):
    try:
        return [float(t) for t in tok]
    except ValueError:
        return None

# ---- Table 1 (baryon / geometry columns only; Vflat (index 14) and e_Vflat (15) are NOT stored)
T1 = {}
for line in open('sparc/SPARC_Lelli2016c.mrt', encoding='utf-8', errors='replace'):
    tok = line.split()
    if len(tok) >= 18:
        v = floats(tok[1:18])
        if v is not None:
            T1[tok[0]] = dict(D=v[1], fD=int(v[3]), Inc=v[4], L=v[6], MHI=v[12], RHI=v[13], Q=int(v[16]))
# ---- mass models: keep R, Vgas, Vdisk, Vbul only (indices 1, 4, 5, 6 of the numeric tokens); Vobs (2), e_Vobs (3) dropped
MM = {}
for line in open('sparc/MassModels_Lelli2016c.mrt', encoding='utf-8', errors='replace'):
    tok = line.split()
    if len(tok) == 10:
        v = floats(tok[1:])
        if v is not None:
            MM.setdefault(tok[0], []).append((v[1], v[4], v[5], v[6]))
# ---- Lelli 2019: Name, log Mb, e_log Mb only
LB = {}
for line in open('sparc/BTFR_Lelli2019.mrt', encoding='utf-8', errors='replace'):
    if len(line) < 24: continue
    name = line[0:12].strip(); f = floats([line[12:18], line[18:24]])
    if name and f is not None and ' ' not in name:
        LB[name] = dict(logMb=f[0], elogMb=f[1])
print(f'Table 1: {len(T1)}; mass models: {len(MM)}; Lelli 2019 entries: {len(LB)}')

def nu(y, m):
    x = np.sqrt(y)
    E = np.exp(-m * x) / (1 + (1 - m) * x)
    return 1 / (1 - E)

def pred_curve(name, m, a0, ud=UD, ub=UB, k=1.0):
    d = np.array(MM[name]); R, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    v2 = Vg * np.abs(Vg) + ud * Vd * np.abs(Vd) + ub * Vb * np.abs(Vb)   # (km/s)^2
    gN = v2 * 1e6 / (R * KPC)                                           # invariant under distance rescaling
    V = np.full_like(R, np.nan); ok = (gN > 0) & (R > 0)
    V[ok] = np.sqrt(nu(gN[ok] / a0, m) * gN[ok] * R[ok] * KPC) / 1e3 * math.sqrt(k)
    return R * k, V, gN / a0

def lelli_flat(V):
    """Lelli et al. 2016b: start from the two outermost points; add inward while |V_i - mean|/mean <= 0.05.
    Returns (Vf, index list) or (None, None) if the first test fails."""
    n = len(V)
    if n < 3 or np.any(~np.isfinite(V[-3:])): return None, None
    idx = [n - 1, n - 2]; mean = V[idx].mean()
    i = n - 3; first = True
    while i >= 0 and np.isfinite(V[i]) and abs(V[i] - mean) / mean <= 0.05:
        idx.append(i); mean = V[idx].mean(); i -= 1; first = False
    if first: return None, None
    return mean, sorted(idx)

names = sorted(n for n in MM if n in T1)
variants = {
    'm1': dict(m=1.0, a0=A0[67.4]), 'm038': dict(m=0.38, a0=A0[67.4]),
    'm1_H70': dict(m=1.0, a0=A0[70.0]), 'm1_H73': dict(m=1.0, a0=A0[73.0]),
    'm1_Dcons': dict(m=1.0, a0=A0[67.4], cons=67.4), 'm038_Dcons': dict(m=0.38, a0=A0[67.4], cons=67.4),
    'm1_H73_Dcons': dict(m=1.0, a0=A0[73.0], cons=73.0),
    'm1_Yup': dict(m=1.0, a0=A0[67.4], ud=UD * 10 ** 0.1, ub=UB * 10 ** 0.1), 'm1_Ydn': dict(m=1.0, a0=A0[67.4], ud=UD * 10 ** -0.1, ub=UB * 10 ** -0.1),
    'm1_Yb05': dict(m=1.0, a0=A0[67.4], ub=0.5),
}
curves = open('btfr_pred_curves.csv', 'w', newline=''); cw = csv.writer(curves)
cw.writerow(['name', 'R_kpc', 'Vpred_m1', 'Vpred_m038', 'y'])
rows = []
for n in names:
    t = T1[n]
    Mgas = 1.33 * t['MHI']; Mst = 0.5 * t['L']
    row = dict(name=n, fD=t['fD'], Inc=t['Inc'], Q=t['Q'], RHI=t['RHI'], gasdom=int(Mgas > Mst), fgas=Mgas / (Mgas + Mst) if Mgas + Mst > 0 else np.nan,
               logMb=LB.get(n, {}).get('logMb', np.nan), elogMb=LB.get(n, {}).get('elogMb', np.nan), inLB=int(n in LB))
    for key, p in variants.items():
        k = (73.0 / p['cons']) if ('cons' in p and t['fD'] == 1) else 1.0
        R, V, y = pred_curve(n, p['m'], p['a0'], p.get('ud', UD), p.get('ub', UB), k)
        Vf, idx = lelli_flat(V)
        row['Vf_' + key] = Vf if Vf is not None else np.nan
        if key == 'm1':
            row['nA'] = len(idx) if idx else 0; row['yout_A'] = float(np.mean(y[idx])) if idx else np.nan
            row['ylast'] = float(y[-1])
            _, V038, _ = pred_curve(n, 0.38, A0[67.4])
            for i in range(len(R)):
                cw.writerow([n, f'{R[i]:.4f}', f'{V[i]:.4f}', f'{V038[i]:.4f}', f'{y[i]:.6g}'])
    rows.append(row)
curves.close()
keys = list(rows[0].keys())
with open('btfr_pred_vflat.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
    for r in rows: w.writerow({k: (f'{v:.6g}' if isinstance(v, float) else v) for k, v in r.items()})

# ---- predicted BTFR (orthogonal total least squares) over Lelli-2019 galaxies with a predicted flat part
def tls(x, y):
    xm, ym = x.mean(), y.mean(); C = np.cov(np.vstack([x - xm, y - ym]))
    w, V = np.linalg.eigh(C); v = V[:, 1]; s = v[1] / v[0]; I = ym - s * xm
    d = (y - s * x - I) / math.sqrt(1 + s * s)
    return s, I, float(np.sqrt(np.mean(d ** 2)))
print('\nPredicted BTFR (log Mb = s log Vf + I; orthogonal TLS; Lelli-2019 galaxies with a predicted flat part):')
for key in variants:
    sel = [r for r in rows if r['inLB'] and np.isfinite(r['logMb']) and np.isfinite(r['Vf_' + key])]
    x = np.log10([r['Vf_' + key] for r in sel]); yv = np.array([r['logMb'] for r in sel])
    s, I, sp_ = tls(x, yv)
    selg = [r for r in sel if r['gasdom']]
    xg = np.log10([r['Vf_' + key] for r in selg]); yg = np.array([r['logMb'] for r in selg])
    sg, Ig, spg = tls(xg, yg)
    print(f'  {key:13s}: N {len(sel):3d}: s = {s:.3f}, I = {I:.3f}, logM(100 km/s) = {2*s+I:.3f} (deep 9.733), sigma_perp = {sp_:.3f} | '
          f'gas-dom N {len(selg):2d}: s = {sg:.3f}, I = {Ig:.3f}, logM(100) = {2*sg+Ig:.3f}, sigma_perp = {spg:.3f}')
r1 = [r for r in rows if r['inLB'] and np.isfinite(r['Vf_m1'])]
print(f"\n  median y_out over the flat points (m = 1): all {np.nanmedian([r['yout_A'] for r in r1]):.3f}; "
      f"gas-dom {np.nanmedian([r['yout_A'] for r in r1 if r['gasdom']]):.3f}; star-dom {np.nanmedian([r['yout_A'] for r in r1 if not r['gasdom']]):.3f}")
print(f"  galaxies with a predicted flat part (m = 1): {sum(np.isfinite(r['Vf_m1']) for r in rows)} of {len(rows)}")
print('Done.')
