# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # II. kötet, 7. fejezet – Klaszterezés
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch07/fejezet07_peldak.m`) Python-változata.* A k-közép, a DBSCAN és a
# hierarchikus klaszterezés saját, a MATLAB-kóddal azonos függvényekkel készül; a scikit-learn/SciPy megfelelői:
# `KMeans`, `DBSCAN`, `silhouette_score`, `scipy.cluster.hierarchy.linkage`, `dendrogram`.

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"
kvantilis = lambda x, p: np.interp(p, (np.arange(1, len(x) + 1) - 0.5) / len(x), np.sort(x))

def pm_egyenletes(n, s):
    u = np.empty(n)
    for i in range(n): s = (16807 * s) % 2147483647; u[i] = s / 2147483647
    return u, s

def pm_normal(n, s):
    m = (n + 1) // 2; u, s = pm_egyenletes(2 * m, s); u1, u2 = u[0::2], u[1::2]; r = np.sqrt(-2 * np.log(u1))
    z = np.empty(2 * m); z[0::2] = r * np.cos(2 * np.pi * u2); z[1::2] = r * np.sin(2 * np.pi * u2)
    return z[:n], s

def hoegyensuly(T, F, CAf, Tf, Tc, UA, k0):
    k = k0 * np.exp(-8750 / T); CA = F * CAf / (F + 100 * k)
    return F * (Tf - T) + 5e4 * 100 * k * CA / (1000 * 0.239) - UA / (1000 * 0.239) * (T - Tc), CA

def cstr_stac(F, CAf, Tf, Tc, UA, k0):
    a, b = 280.0, 450.0
    for _ in range(200):
        m = (a + b) / 2
        if hoegyensuly(m, F, CAf, Tf, Tc, UA, k0)[0] > 0: a = m
        else: b = m
    T = (a + b) / 2; return T, hoegyensuly(T, F, CAf, Tf, Tc, UA, k0)[1]


def cstr_uzemmod(n, Fn, Tcn, s):
    Z, s = pm_normal(11 * n, s); Z = Z.reshape(n, 11); X = np.empty((n, 7))
    for i, z in enumerate(Z):
        F, CAf, Tf, Tc = Fn + 2 * z[0], 1 + 0.02 * z[1], 350 + z[2], Tcn + 0.8 * z[3]
        T, CA = cstr_stac(F, CAf, Tf, Tc, 1.5e5, 7.2e10); Q = 1.5e5 * (T - Tc) / 60000
        X[i] = [F + 0.5 * z[4], CAf + 0.005 * z[5], Tf + 0.2 * z[6], Tc + 0.2 * z[7], T + 0.2 * z[8], CA + 0.005 * z[9], Q * (1 + 0.01 * z[10])]
    return X, s

def legkozelebbi(Z, C): return np.argmin(np.column_stack([np.sum((Z - c) ** 2, 1) for c in C]), 1)

def kmeans_(Z, C, maxit=100):
    C = C.copy(); l = legkozelebbi(Z, C)
    for it in range(1, maxit + 1):
        for j in range(len(C)):
            if np.any(l == j): C[j] = Z[l == j].mean(0)
        ln = legkozelebbi(Z, C)
        if np.array_equal(ln, l): break
        l = ln
    return l, C, np.sum((Z - C[l]) ** 2), it

def init_pc1(Z, k):
    v = np.linalg.svd(Z - Z.mean(0), full_matrices=False)[2][0]; o = np.argsort(Z @ v, kind="stable"); n = len(Z)
    return Z[o[np.floor((np.arange(1, k + 1) - 0.5) * n / k).astype(int)]].copy()

def init_maximin(Z, k):
    i = int(np.argmin(np.sum((Z - Z.mean(0)) ** 2, 1))); idx = [i]; dm = np.sum((Z - Z[i]) ** 2, 1)
    for _ in range(1, k): i = int(np.argmax(dm)); idx.append(i); dm = np.minimum(dm, np.sum((Z - Z[i]) ** 2, 1))
    return Z[idx].copy()

def tavolsag(Z): return np.sqrt(np.column_stack([np.sum((Z - z) ** 2, 1) for z in Z]))

def sziluett(Z, l):
    D = tavolsag(Z); si = np.zeros(len(Z))
    for i in range(len(Z)):
        sajat = l == l[i]; ns = sajat.sum()
        if ns == 1: continue
        a = D[i, sajat].sum() / (ns - 1); b = min(D[i, l == c].mean() for c in np.unique(l) if c != l[i])
        si[i] = (b - a) / max(a, b)
    return si.mean()

def dbscan_(Z, eps, minpts):
    D = tavolsag(Z); n = len(Z); N = [np.flatnonzero(D[:, i] <= eps) for i in range(n)]
    mag = np.array([len(v) >= minpts for v in N]); l = np.zeros(n, int); c = 0
    for i in range(n):
        if l[i] != 0 or not mag[i]: continue
        c += 1; l[i] = c; sor = [i]
        while sor:
            j = sor.pop(0)
            if not mag[j]: continue
            for m in N[j]:
                if l[m] == 0: l[m] = c; sor.append(m)
    return l, mag

def aggl_klaszter(D, modszer):
    n = len(D); aktiv = list(range(n)); meret = np.ones(2 * n - 1); L = np.zeros((n - 1, 3))
    DD = np.full((2 * n - 1, 2 * n - 1), np.inf); DD[:n, :n] = D; np.fill_diagonal(DD, np.inf)
    for k in range(n - 1):
        best, bi, bj = np.inf, -1, -1
        for a in range(len(aktiv)):
            for b in range(a + 1, len(aktiv)):
                d = DD[aktiv[a], aktiv[b]]
                if d < best: best, bi, bj = d, aktiv[a], aktiv[b]
        uj = n + k; L[k] = [bi + 1, bj + 1, best]
        aktiv = [m for m in aktiv if m not in (bi, bj)]
        for m in aktiv:
            if modszer == "single": d = min(DD[bi, m], DD[bj, m])
            elif modszer == "complete": d = max(DD[bi, m], DD[bj, m])
            else: d = (meret[bi] * DD[bi, m] + meret[bj] * DD[bj, m]) / (meret[bi] + meret[bj])
            DD[uj, m] = DD[m, uj] = d
        meret[uj] = meret[bi] + meret[bj]; aktiv.append(uj)
    return L

def aggl_vagas(L, k):
    n = len(L) + 1; tag = [[i] for i in range(n)] + [[] for _ in range(n - 1)]
    for s_ in range(n - k):
        i, j = int(L[s_, 0]) - 1, int(L[s_, 1]) - 1; tag[n + s_] = tag[i] + tag[j]; tag[i] = []; tag[j] = []
    cs = sorted([t for t in tag if t], key=min); c = np.zeros(n, int)
    for i, t in enumerate(cs, 1): c[t] = i
    return c

# %% [markdown]
# ## Adatok: a CSTR három üzemmódja és az átállások

# %%
s = 2025; X, cimke = [], []
for j, (Fn, Tcn) in enumerate([(80, 324), (100, 331), (120, 338)], 1):
    Xj, s = cstr_uzemmod(150, Fn, Tcn, s); X.append(Xj); cimke += [j] * 150
u, s = pm_egyenletes(30, s)
for i in range(30):
    Xj, s = cstr_uzemmod(1, 80 + 40 * u[i], 324 + 14 * u[i], s); X.append(Xj); cimke.append(4)
X = np.vstack(X); cimke = np.array(cimke); mX, sX = X.mean(0), X.std(0, ddof=1); Z = (X - mX) / sX; n = len(Z)

# %% [markdown]
# ## 7.1. példa – k-közép

# %%
W, S = np.zeros(7), np.zeros(7)
print(f"{'k':3s} {'WCSS':>9s} {'lépés':>6s} {'sziluett':>9s}   klaszterméretek")
for k in range(2, 7):
    l, C, W[k], it = kmeans_(Z, init_pc1(Z, k)); S[k] = sziluett(Z, l)
    print(f"{k:<3d} {W[k]:9.1f} {it:6d} {S[k]:9.3f}   " + "".join(f"{v} " for v in np.bincount(l, minlength=k)))
l3, C3, _, _ = kmeans_(Z, init_pc1(Z, 3))
K = np.zeros((4, 3), int); np.add.at(K, (cimke - 1, l3), 1)
print("valódi üzemmód (sor: 1-3 és átállás) - klaszter (oszlop):")
for r in K: print("  " + "".join(f"{v:5d}" for v in r))
Cv = C3 * sX + mX
print("középpontok: F [L/min], Tc [K], T [K], cA [mol/L]:")
for c in Cv: print(f"  {c[0]:7.1f} {c[3]:7.1f} {c[4]:7.1f} {c[5]:7.3f}")

# %% [markdown]
# ## 7.2. példa – DBSCAN

# %%
D = tavolsag(Z); d5 = np.sort(D, 0)[4]
print("az 5. szomszéd távolságának kvantilisei (50, 90, 95 %): " + "".join(f"{v:.3f} " for v in kvantilis(d5, [0.5, 0.9, 0.95])))
for e in [0.6, 0.7, 0.8, 0.9, 1.0, 1.2]:
    ld, mg = dbscan_(Z, e, 5)
    print(f"eps = {e:.1f}: {ld.max()} klaszter, {np.sum(ld == 0):3d} zajpont, méretek: " + "".join(f"{v} " for v in np.bincount(ld)[1:]))
ld, mg = dbscan_(Z, 0.9, 5); Kd = np.zeros((4, ld.max() + 1), int); np.add.at(Kd, (cimke - 1, ld), 1)
print("eps = 0,9: valódi üzemmód (sor) - zaj és klaszterek (oszlop):")
for r in Kd: print("  " + "".join(f"{v:5d}" for v in r))
T2 = Z @ np.linalg.svd(Z - Z.mean(0), full_matrices=False)[2][:2].T
fig, ax = plt.subplots(1, 3, figsize=(14, 4)); ax[0].scatter(*T2.T, c=cimke, s=8); ax[1].scatter(*T2.T, c=l3, s=8)
ax[2].scatter(*T2[ld > 0].T, c=ld[ld > 0], s=8); ax[2].plot(*T2[ld == 0].T, "kx"); plt.show()

# %% [markdown]
# ## 7.3. példa – hierarchikus klaszterezés: változócsoportok

# %%
Dd = pd.read_csv(adat + "distillation-tower.csv"); nevek = list(Dd.columns[1:]); Dm = Dd.iloc[:, 1:].to_numpy()
Dv = 1 - np.abs(np.corrcoef(Dm.T)); L = aggl_klaszter(Dv, "average")
print("az utolsó öt összevonás magassága: " + "".join(f"{v:.3f} " for v in L[-5:, 2]))
cv = aggl_vagas(L, 5)
for j in range(1, 6): print(f"{j}. csoport ({np.sum(cv == j):2d}): " + ", ".join(np.array(nevek)[cv == j]))

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
A, B = {0, 1, 2, 5, 6}, {0, 2, 3, 4, 5, 7, 9}
print(f"7.1: Jaccard(A, B) = {len(A & B)}/{len(A | B)} = {len(A & B)/len(A | B):.3f}")
p101, p102, p103 = np.array([1, 0, 1, 0, 0, 0]), np.array([1, 0, 1, 0, 1, 0]), np.array([1, 1, 0, 0, 0, 0])
db = lambda a, b: np.sum(a != b) / np.sum(a | b)
print(f"     aszimmetrikus bináris távolság: P-101 és P-102: {db(p101, p102):.2f}, P-101 és P-103: {db(p101, p103):.2f}, P-103 és P-102: {db(p103, p102):.2f}")
x1, x2 = np.array([1, 2, 3.]), np.array([4, 6, 3.])
print(f"7.2: Manhattan {np.sum(np.abs(x1-x2)):g}, euklideszi {np.linalg.norm(x1-x2):g}, Minkowski (q = 3) {np.sum(np.abs(x1-x2)**3)**(1/3):.4f}, "
      f"Csebisev {np.max(np.abs(x1-x2)):g}, koszinusz-hasonlóság {x1@x2/(np.linalg.norm(x1)*np.linalg.norm(x2)):.4f}")
D5 = np.array([[0, .10, .90, .35, .80], [.10, 0, .30, .40, .50], [.90, .30, 0, .60, .70], [.35, .40, .60, 0, .20], [.80, .50, .70, .20, 0]])
for nm, m in (("7.3: single", "single"), ("     complete", "complete")):
    print(f"{nm}: " + "".join(f"({int(a)},{int(b)}) {h:.2f}; " for a, b, h in aggl_klaszter(D5, m)))
lm, _, Wm, _ = kmeans_(Z, init_maximin(Z, 3))
print(f"7.4: k = 3, legtávolabbi pont kezdés: WCSS = {Wm:.1f}, méretek " + "".join(f"{v} " for v in np.bincount(lm)) + f"; PC1-kvantilis kezdés: WCSS = {W[3]:.1f}")
dn = Dm[:, :-1]; Zd = (dn - dn.mean(0)) / dn.std(0, ddof=1); yd = Dm[:, -1]; out = "7.5: torony, k-közép: "
for k in range(2, 5):
    lt = kmeans_(Zd, init_pc1(Zd, k))[0]
    out += f"k = {k}: sziluett {sziluett(Zd, lt):.3f}, gőznyomás-átlagok " + "".join(f"{yd[lt == j].mean():.1f} " for j in range(k)) + "; "
print(out)
