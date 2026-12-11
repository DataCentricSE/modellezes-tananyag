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
# # II. kötet, 5. fejezet – Dimenziócsökkentés: PCA, PCR, PLS
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch05/fejezet05_peldak.m`) Python-változata.* A PCA, a PCR és a PLS
# (NIPALS) saját, a MATLAB-kóddal azonos függvényekkel készül; a scikit-learn megfelelői: `PCA`, `PLSRegression`.
# A CSTR-adatok determinisztikus (Park–Miller + Box–Muller) zajjal készülnek, így egyeznek a MATLAB-adatokkal.

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"
rmse_ = lambda y, yh: np.sqrt(np.mean((y - yh) ** 2))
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

def cstr_adatok(n, hiba, s):
    Z, s = pm_normal(11 * n, s); Z = Z.reshape(n, 11); X = np.empty((n, 7))
    for i, z in enumerate(Z):
        F, CAf, Tf, Tc = 100 + 4 * z[0], 1 + 0.03 * z[1], 350 + 2 * z[2], 330 + 1.5 * z[3]; UA, k0 = 1.5e5, 7.2e10
        if hiba == "hutes": UA *= 0.8
        if hiba == "katalizator": k0 *= 0.7
        if hiba == "betap": CAf += 0.1
        T, CA = cstr_stac(F, CAf, Tf, Tc, UA, k0); Q = UA * (T - Tc) / 60000
        Tm = T + 1.5 if hiba == "szenzor" else T
        X[i] = [F + 0.5 * z[4], CAf + 0.005 * z[5], Tf + 0.2 * z[6], Tc + 0.2 * z[7], Tm + 0.2 * z[8], CA + 0.005 * z[9], Q * (1 + 0.01 * z[10])]
    return X, s

def pls1_nipals(X, y, K):
    X, y = X.copy(), y.copy(); m = X.shape[1]; W, P, q = np.zeros((m, K)), np.zeros((m, K)), np.zeros(K)
    for h in range(K):
        w = X.T @ y; w /= np.linalg.norm(w); t = X @ w; tt = t @ t
        P[:, h] = X.T @ t / tt; q[h] = y @ t / tt; W[:, h] = w
        X -= np.outer(t, P[:, h]); y = y - q[h] * t
    return W @ np.linalg.solve(P.T @ W, q)

def pcr_illeszt(X, y, K):
    V = np.linalg.svd(X, full_matrices=False)[2][:K].T; T = X @ V
    return V @ np.linalg.solve(T.T @ T, T.T @ y)

# %% [markdown]
# ## 5.1. példa – PCA lépésenként

# %%
X = np.array([[1, 2], [3, 3], [3, 5], [5, 4], [5, 6], [6, 5], [8, 7], [9, 8]], float)
xm = X.mean(0); Phi = X - xm; S = Phi.T @ Phi / (len(X) - 1)
lam, U = np.linalg.eigh(S); o = np.argsort(lam)[::-1]; lam, U = lam[o], U[:, o]; U = U * np.sign(U[0])
Y = Phi @ U
print("átlag: " + "".join(f"{v:.3f} " for v in xm))
print("kovarianciamátrix: [{:.3f} {:.3f}; {:.3f} {:.3f}]".format(*S.ravel()))
print(f"sajátértékek: {lam[0]:.3f}, {lam[1]:.3f}; magyarázott variancia: {100*lam[0]/lam.sum():.1f} %, {100*lam[1]/lam.sum():.1f} %")
print(f"u1 = [{U[0,0]:.3f} {U[1,0]:.3f}], u2 = [{U[0,1]:.3f} {U[1,1]:.3f}]")
print("az első három minta score-jai (y1, y2): " + "".join(f"({a:.3f}, {b:.3f}) " for a, b in Y[:3]))

# %% [markdown]
# ## 5.2. példa – a desztillációs torony főkomponensei

# %%
Dd = pd.read_csv(adat + "distillation-tower.csv"); nevek = list(Dd.columns[1:-1])
Xd = Dd.iloc[:, 1:-1].to_numpy(); yd = Dd["VapourPressure"].to_numpy()
Zd = (Xd - Xd.mean(0)) / Xd.std(0, ddof=1)
_, Sd, Vdt = np.linalg.svd(Zd, full_matrices=False); Vd = Vdt.T; Vd = Vd * np.sign(Vd.sum(0))
ld = Sd**2 / (len(Zd) - 1); kum = np.cumsum(ld) / ld.sum()
print("sajátértékek (1-6): " + "".join(f"{v:.3f} " for v in ld[:6]))
print("kumulált magyarázott variancia (1-6): " + "".join(f"{v:.3f} " for v in kum[:6]))
K90 = int(np.argmax(kum >= 0.9)) + 1; print(f"a variancia 90 %-ához {K90} főkomponens kell")
Td = Zd @ Vd[:, :2]
for k in range(2):
    o = np.argsort(-np.abs(Vd[:, k]), kind="stable")[:3]
    print(f"PC{k+1} legnagyobb loadingjai: " + ", ".join(f"{nevek[i]} ({Vd[i, k]:+.2f})" for i in o))
    print(f"     korreláció a gőznyomással: {np.corrcoef(Td[:, k], yd)[0, 1]:+.3f}")
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].bar(range(1, 11), 100 * ld[:10] / ld.sum()); ax[0].plot(range(1, 11), 100 * kum[:10], "ro-")
sc = ax[1].scatter(Td[:, 0], Td[:, 1], c=yd, s=10); plt.colorbar(sc, ax=ax[1])
ax[2].plot(Vd[:, 0], Vd[:, 1], "b.")
for i, nv in enumerate(nevek): ax[2].text(Vd[i, 0], Vd[i, 1], nv, fontsize=6)
plt.show()

# %% [markdown]
# ## 5.3. példa – folyamatmonitorozás: T² és SPE

# %%
s = 12345
Xn, s = cstr_adatok(500, "", s); mu, sd = Xn.mean(0), Xn.std(0, ddof=1); Z = (Xn - mu) / sd
_, Sz, Vzt = np.linalg.svd(Z, full_matrices=False); Vz = Vzt.T; lz = Sz**2 / (len(Z) - 1); kz = np.cumsum(lz) / lz.sum()
K = int(np.argmax(kz >= 0.9)) + 1; P = Vz[:, :K]
print("sajátértékek: " + "".join(f"{v:.3f} " for v in lz)); print("kumulált: " + "".join(f"{v:.3f} " for v in kz) + f" -> K = {K}")
stat = lambda Zx, P, l: (np.sum((Zx @ P) ** 2 / l, 1), np.sum((Zx - Zx @ P @ P.T) ** 2, 1))
T2, SPE = stat(Z, P, lz[:K]); hT, hQ = kvantilis(T2, 0.99), kvantilis(SPE, 0.99)
print(f"határok: T2 = {hT:.2f}, SPE = {hQ:.4f}")
hibak = ["", "hutes", "szenzor", "katalizator", "betap"]
cimke = ["normál", "hűtés romlik", "T-szenzor +1,5 K", "katalizátor", "betáplálás"]
T2t, SPEt = [], []
print(f"{'eset':18s} {'T2 [%]':>8s} {'SPE [%]':>8s} {'együtt':>8s}")
for h, c in zip(hibak, cimke):
    Xt, s = cstr_adatok(100, h, s); t2, spe = stat((Xt - mu) / sd, P, lz[:K]); T2t += list(t2); SPEt += list(spe)
    print(f"{c:18s} {100*np.mean(t2 > hT):8.0f} {100*np.mean(spe > hQ):8.0f} {100*np.mean((t2 > hT) | (spe > hQ)):8.0f}")
fig, ax = plt.subplots(2, 1, figsize=(10, 5), sharex=True)
ax[0].semilogy(T2t, "b.-", ms=3); ax[0].axhline(hT, color="r", ls="--"); ax[1].semilogy(SPEt, "b.-", ms=3); ax[1].axhline(hQ, color="r", ls="--"); plt.show()

# %% [markdown]
# ## 5.4. példa – PCR és PLS: a debutanizer dinamikus soft sensora

# %%
B = pd.read_csv(adat + "debutanizer.csv").to_numpy(); U, yb = B[:, :7], B[:, 7]; nb = len(yb)
kesl = [0, 5, 10, 15, 20]; F = np.hstack([U[20 - l:nb - l] for l in kesl]); yy = yb[20:]; h = len(yy) // 2
Xtr, ytr, Xte, yte = F[:h], yy[:h], F[h:], yy[h:]
Kmax, nf, n = 20, 5, len(ytr); f = np.floor(np.arange(n) * nf / n).astype(int); cvr = np.zeros((Kmax, 2))
for k in range(nf):
    t, v = f != k, f == k; m1, s1 = Xtr[t].mean(0), Xtr[t].std(0, ddof=1); ym = ytr[t].mean()
    Zt, Zv = (Xtr[t] - m1) / s1, (Xtr[v] - m1) / s1
    for kk in range(1, Kmax + 1):
        cvr[kk - 1, 0] += np.sum((ytr[v] - ym - Zv @ pcr_illeszt(Zt, ytr[t] - ym, kk)) ** 2)
        cvr[kk - 1, 1] += np.sum((ytr[v] - ym - Zv @ pls1_nipals(Zt, ytr[t] - ym, kk)) ** 2)
cvr = np.sqrt(cvr / n)
m1, s1, ym = Xtr.mean(0), Xtr.std(0, ddof=1), ytr.mean(); Ztr, Zte = (Xtr - m1) / s1, (Xte - m1) / s1
ter = np.array([[rmse_(yte, ym + Zte @ pcr_illeszt(Ztr, ytr - ym, kk)), rmse_(yte, ym + Zte @ pls1_nipals(Ztr, ytr - ym, kk))] for kk in range(1, Kmax + 1)])
print(f"{'K':3s} {'PCR CV':>9s} {'PCR teszt':>9s} {'PLS CV':>9s} {'PLS teszt':>9s}")
for kk in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20]: print(f"{kk:<3d} {cvr[kk-1,0]:9.4f} {ter[kk-1,0]:9.4f} {cvr[kk-1,1]:9.4f} {ter[kk-1,1]:9.4f}")
Kp, Kl = int(np.argmin(cvr[:, 0])) + 1, int(np.argmin(cvr[:, 1])) + 1
bo = np.linalg.lstsq(Ztr, ytr - ym, rcond=None)[0]
print(f"CV szerint: PCR K = {Kp} (teszt RMSE {ter[Kp-1,0]:.4f}), PLS K = {Kl} (teszt RMSE {ter[Kl-1,1]:.4f}); OLS (35 bemenet): {rmse_(yte, ym + Zte @ bo):.4f}")
plt.plot(range(1, 21), cvr[:, 0], "bo--", range(1, 21), ter[:, 0], "bo-", range(1, 21), cvr[:, 1], "rs--", range(1, 21), ter[:, 1], "rs-"); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
X1 = np.array([[1, 2], [3, 4], [5, 6]], float); S1 = np.cov(X1.T); l1, U1 = np.linalg.eigh(S1); o = np.argsort(l1)[::-1]
l1, U1 = l1[o], U1[:, o]; U1 = U1 * np.sign(U1[0]); l1 = np.round(l1 * 1e10) / 1e10 + 0.0
print("5.1: S = [{:g} {:g}; {:g} {:g}], ".format(*S1.ravel()) + f"sajátértékek {l1[0]:g}, {l1[1]:g}; u1 = [{U1[0,0]:.3f} {U1[1,0]:.3f}], "
      f"u2 = [{U1[0,1]:.3f} {U1[1,1]:.3f}]; score-ok y1 = " + "".join(f"{v:.3f} " for v in (X1 - X1.mean(0)) @ U1[:, 0]))
print(f"5.2: sum(SPE)/(n-1) = {SPE.sum()/(len(Z)-1):.5f}; az elhagyott sajátértékek összege = {lz[K:].sum():.5f}")
print(f"5.3: torony: PC1 {100*ld[0]/ld.sum():.1f} %; 90 %-hoz K = {np.argmax(kum >= 0.9)+1}, 95 %-hoz K = {np.argmax(kum >= 0.95)+1}, 99 %-hoz K = {np.argmax(kum >= 0.99)+1}")
P2 = Vz[:, :2]; t2n, spen = stat(Z, P2, lz[:2]); h2T, h2Q = kvantilis(t2n, 0.99), kvantilis(spen, 0.99)
s2 = 12345; _, s2 = cstr_adatok(500, "", s2); r2 = []
for h in hibak:
    Xt, s2 = cstr_adatok(100, h, s2); t2, spe = stat((Xt - mu) / sd, P2, lz[:2]); r2.append(100 * np.mean((t2 > h2T) | (spe > h2Q)))
print("5.4: K = 2: jelzési arány (normál, hűtés, szenzor, katalizátor, betáplálás): " + "".join(f"{v:.0f} " for v in r2) + "%")
w1 = Ztr.T @ (ytr - ym); w1 /= np.linalg.norm(w1); o = np.argsort(-np.abs(w1), kind="stable")[:5]
print("5.5: az első PLS-súlyvektor legnagyobb elemei: " + ", ".join(f"u{i % 7 + 1}(t-{kesl[i // 7]}) {w1[i]:+.3f}" for i in o))
