"""Stage 2: compare the baryon-only predictions with the observed flat velocities (first step that reads V_obs).
Run through scripts/btfr_headline.py.
"""
import csv, math
import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

KPC = 3.0857e19; A0 = 1.3926e-10
rng = np.random.default_rng(118)
def floats(tok):
    try: return [float(t) for t in tok]
    except ValueError: return None

P = {r['name']: r for r in csv.DictReader(open('btfr_pred_vflat.csv'))}
C = {}
for r in csv.DictReader(open('btfr_pred_curves.csv')):
    C.setdefault(r['name'], []).append((float(r['R_kpc']), float(r['Vpred_m1']), float(r['Vpred_m038']), float(r['y'])))
MM = {}
for line in open('sparc/MassModels_Lelli2016c.mrt', encoding='utf-8', errors='replace'):
    tok = line.split()
    if len(tok) == 10:
        v = floats(tok[1:])
        if v is not None: MM.setdefault(tok[0], []).append((v[1], v[2], v[3]))
LB = {}
for line in open('sparc/BTFR_Lelli2019.mrt', encoding='utf-8', errors='replace'):
    if len(line) < 48: continue
    name = line[0:12].strip(); f = floats([line[12:18], line[18:24], line[24:30], line[30:36], line[36:42], line[42:48]])
    if name and f is not None and ' ' not in name:
        LB[name] = dict(logMb=f[0], elogMb=f[1], Inc=f[2], eInc=f[3], Vf=f[4], eVf=f[5])

def lelli_flat(V):
    n = len(V)
    if n < 3: return None, None
    idx = [n - 1, n - 2]; mean = V[idx].mean(); i = n - 3; first = True
    while i >= 0 and abs(V[i] - mean) / mean <= 0.05:
        idx.append(i); mean = V[idx].mean(); i -= 1; first = False
    if first: return None, None
    return mean, sorted(idx)

def nu(y, m):
    x = np.sqrt(y); E = np.exp(-m * x) / (1 + (1 - m) * x); return 1 / (1 - E)

def boot_med(x, n=4000):
    x = np.asarray(x); b = [np.median(rng.choice(x, len(x))) for _ in range(n)]
    return np.median(x), np.percentile(b, 16), np.percentile(b, 84)

# ---- definition B: observed algorithm selects points; average the hashed predicted curve over the same points
G = []
for n, lb in LB.items():
    if lb['Vf'] <= 0 or n not in MM or n not in C: continue
    d = np.array(MM[n]); R, Vo, eV = d[:, 0], d[:, 1], d[:, 2]
    cv = np.array(C[n])
    if len(cv) != len(R) or np.max(np.abs(cv[:, 0] - R)) > 1e-3: continue
    Vf_obs, idx = lelli_flat(Vo)
    if idx is None: continue
    Vp1, Vp038, yv = cv[idx, 1], cv[idx, 2], cv[idx, 3]
    if np.any(~np.isfinite(Vp1)): continue
    p = P[n]
    G.append(dict(name=n, R=R, idx=idx, Vo=Vo, Vf_obs=Vf_obs, Vf_L=lb['Vf'], eVf=lb['eVf'], logMb=lb['logMb'], elogMb=lb['elogMb'],
                  Vp1=Vp1.mean(), Vp038=Vp038.mean(), yout=float(np.mean(yv)), gN=yv * A0, Rf=R[idx],
                  gasdom=int(p['gasdom']), fgas=float(p['fgas']), Inc=lb['Inc'], fD=int(p['fD']), RHI=float(p['RHI']),
                  VfA=float(p['Vf_m1']), VfA038=float(p['Vf_m038'])))
print(f'matched galaxies (Lelli 2019 Vf > 0, observed flat part by the Lelli 2016b algorithm): {len(G)}; gas-dominated {sum(g["gasdom"] for g in G)}')
rat = np.array([g['Vf_obs'] / g['Vf_L'] for g in G])
print(f'  sanity: my observed-algorithm Vf / Lelli 2019 Vf: median {np.median(rat):.4f}; within 1 %: {np.mean(abs(rat-1) < 0.01):.2f}; within 3 %: {np.mean(abs(rat-1) < 0.03):.2f}')

def report(label, f):
    for sub, cond in (('all', lambda g: True), ('gas-dominated', lambda g: g['gasdom'] == 1), ('star-dominated', lambda g: g['gasdom'] == 0)):
        x = [f(g) for g in G if cond(g)]
        m, lo, hi = boot_med(x)
        print(f'  {label:44s} {sub:15s} N {len(x):3d}: median {m:+.4f} [{lo:+.4f}, {hi:+.4f}], mean {np.mean(x):+.4f}, rms {np.std(x):.4f}')

print('\n=== per-galaxy residuals log10(V_obs,flat / V_pred,flat)  (definition B: same points)')
report('m = 1 (PRIMARY)', lambda g: math.log10(g['Vf_obs'] / g['Vp1']))
report('m = 0.38 (UNDER CONDITION m fitted)', lambda g: math.log10(g['Vf_obs'] / g['Vp038']))
report('m = 1, consistent distances (flow x 73/67.4)', lambda g: math.log10(g['Vf_obs'] / (g['Vp1'] * (math.sqrt(73 / 67.4) if g['fD'] == 1 else 1.0))))
def vpress(g):
    rd = g['RHI'] / 2 if g['RHI'] > 0 else np.nan
    Vc = np.sqrt(g['Vo'][g['idx']] ** 2 + 100.0 * g['Rf'] / rd)
    return Vc.mean()
report('m = 1, pressure support (c85: sigma 10, r_d R_HI/2)', lambda g: math.log10(vpress(g) / g['Vp1']) if np.isfinite(vpress(g)) else math.log10(g['Vf_obs'] / g['Vp1']))
print('\n=== definition A (Lelli 2019 Vf against the predicted-curve flat part), where both exist')
GA = [g for g in G if np.isfinite(g['VfA'])]
for lab, key in (('m = 1', 'VfA'), ('m = 0.38', 'VfA038')):
    x = [math.log10(g['Vf_L'] / g[key]) for g in GA if np.isfinite(g[key])]
    xg = [math.log10(g['Vf_L'] / g[key]) for g in GA if np.isfinite(g[key]) and g['gasdom']]
    print(f'  {lab}: N {len(x)}: median {np.median(x):+.4f}; gas-dominated N {len(xg)}: median {np.median(xg):+.4f}')
# sensitivity variants (definition A, baryon-only predictions)
for key in ('m1_H70', 'm1_H73', 'm1_H73_Dcons', 'm1_Yup', 'm1_Ydn', 'm1_Yb05', 'm1_Dcons'):
    x = [math.log10(g['Vf_L'] / float(P[g['name']]['Vf_' + key])) for g in G if np.isfinite(float(P[g['name']]['Vf_' + key]))]
    xg = [math.log10(g['Vf_L'] / float(P[g['name']]['Vf_' + key])) for g in G if np.isfinite(float(P[g['name']]['Vf_' + key])) and g['gasdom']]
    print(f'  variant {key:13s}: N {len(x)}: median {np.median(x):+.4f}; gas-dominated median {np.median(xg):+.4f}')

print('\n=== trends of the m = 1 residual (definition B)')
res = np.array([math.log10(g['Vf_obs'] / g['Vp1']) for g in G])
for lab, arr in (('y_out', [g['yout'] for g in G]), ('gas fraction', [g['fgas'] for g in G]), ('inclination', [g['Inc'] for g in G]),
                 ('log Mb', [g['logMb'] for g in G])):
    rho, pv = spearmanr(arr, res); print(f'  Spearman vs {lab:12s}: rho = {rho:+.3f} (p = {pv:.3g})')
for fd in sorted(set(g['fD'] for g in G)):
    x = [math.log10(g['Vf_obs'] / g['Vp1']) for g in G if g['fD'] == fd]
    print(f'  distance method f_D = {fd}: N {len(x):3d}, median {np.median(x):+.4f}')
yb = np.array([g['yout'] for g in G])
for lo_, hi_ in ((0, 0.03), (0.03, 0.1), (0.1, 0.3), (0.3, 10)):
    s = (yb >= lo_) & (yb < hi_)
    if s.sum(): print(f'  y_out in [{lo_}, {hi_}): N {s.sum():3d}, median residual {np.median(res[s]):+.4f}')

print('\n=== scatter')
ev = np.array([g['eVf'] / g['Vf_L'] / math.log(10) for g in G]); em = np.array([g['elogMb'] / 4 for g in G])
for sub, cond in (('all', np.ones(len(G), bool)), ('gas-dominated', np.array([g['gasdom'] == 1 for g in G]))):
    r = res[cond]; err2 = (ev[cond] ** 2 + em[cond] ** 2)
    def nll(s):
        v = err2 + s[0] ** 2; return 0.5 * np.sum((r - np.median(r)) ** 2 / v + np.log(v))
    si = minimize(nll, [0.02], bounds=[(0, 0.3)]).x[0]
    print(f'  {sub:13s}: residual rms {np.std(r):.4f} dex; median error (V and Mb/4 in quadrature) {np.sqrt(np.median(err2)):.4f}; ML intrinsic scatter {si:.4f} dex')

print('\n=== BTFR fits')
def ml_orth(x, y, sx, sy):
    def nll(p):
        s, I, sp = p; v = (sy ** 2 + s * s * sx ** 2) / (1 + s * s) + sp ** 2
        d = (y - s * x - I) / math.sqrt(1 + s * s); return 0.5 * np.sum(d * d / v + np.log(v))
    return minimize(nll, [3.8, 2.0, 0.03], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-8, maxiter=20000)).x
def tls(x, y):
    xm, ym = x.mean(), y.mean(); Cm = np.cov(np.vstack([x - xm, y - ym])); w, V = np.linalg.eigh(Cm); v = V[:, 1]
    s = v[1] / v[0]; I = ym - s * xm; d = (y - s * x - I) / math.sqrt(1 + s * s); return s, I, float(np.sqrt(np.mean(d ** 2)))
for sub, cond in (('all', lambda g: True), ('gas-dominated', lambda g: g['gasdom'] == 1)):
    S = [g for g in G if cond(g)]
    x = np.log10([g['Vf_L'] for g in S]); y = np.array([g['logMb'] for g in S])
    sx = np.array([g['eVf'] / g['Vf_L'] / math.log(10) for g in S]); sy = np.array([g['elogMb'] for g in S])
    so, Io, spo = ml_orth(x, y, sx, sy)
    xp1 = np.log10([g['Vp1'] for g in S]); xp038 = np.log10([g['Vp038'] for g in S])
    s1, I1, sp1 = tls(xp1, y); s38, I38, sp38 = tls(xp038, y)
    print(f'  {sub:13s} N {len(S):3d}: observed (ML orth.) s = {so:.3f}, I = {Io:.3f}, sigma_perp = {abs(spo):.3f}, logM(100) = {2*so+Io:.3f}'
          + (f'  [Lelli 2019: 3.85 +- 0.09, 1.99 +- 0.18, 0.026; logM(100) = {2*3.85+1.99:.3f}]' if sub == 'all' else ''))
    print(f'  {"":13s}        predicted m = 1 (TLS):    s = {s1:.3f}, I = {I1:.3f}, sigma_perp = {sp1:.3f}, logM(100) = {2*s1+I1:.3f}')
    print(f'  {"":13s}        predicted m = 0.38 (TLS): s = {s38:.3f}, I = {I38:.3f}, sigma_perp = {sp38:.3f}, logM(100) = {2*s38+I38:.3f}')
    Aobs = np.median([10 ** g['logMb'] / g['Vf_L'] ** 4 for g in S]); Ap1 = np.median([10 ** g['logMb'] / g['Vp1'] ** 4 for g in S])
    print(f'  {"":13s}        slope-4 normalisation A (median Mb/V^4): observed {Aobs:.1f}, predicted m = 1 {Ap1:.1f}, deep 1/(G a0) 54.1'
          + ('  [McGaugh 2012 gas-rich: 47 +- 6]' if sub == 'gas-dominated' else ''))

print('\n=== the a0 that zeroes the median residual (m = 1, definition B), and its 2pi equivalent')
def med_res(a0p, cond):
    out = []
    for g in G:
        if not cond(g): continue
        V = np.sqrt(nu(g['gN'] / a0p, 1.0) * g['gN'] * g['Rf'] * KPC) / 1e3
        out.append(math.log10(g['Vf_obs'] / V.mean()))
    return np.median(out)
for sub, cond in (('all', lambda g: True), ('gas-dominated', lambda g: g['gasdom'] == 1), ('star-dominated', lambda g: g['gasdom'] == 0)):
    lo, hi = 0.3e-10, 3e-10
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if med_res(mid, cond) > 0: lo = mid
        else: hi = mid
    a0z = math.sqrt(lo * hi)
    print(f'  {sub:14s}: a0 = {a0z:.4e} (ratio {a0z/A0:.3f}); 2pi equivalent = 2pi x {A0/a0z:.3f}')
print('Done.')
