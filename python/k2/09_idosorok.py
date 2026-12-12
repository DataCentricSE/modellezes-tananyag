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
# # II. kötet, 9. fejezet – Idősorok elemzése és előrejelzése
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch09/fejezet09_peldak.m`) Python-változata.* A felbontás, a Holt–Winters-
# módszer és az AR-modellek saját, a MATLAB-kóddal azonos függvényekkel készülnek; a statsmodels megfelelői:
# `seasonal_decompose`, `STL`, `ExponentialSmoothing`, `AutoReg`, `ARIMA`, `plot_acf`, `plot_pacf`.

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"
rmse_ = lambda y, yh: np.sqrt(np.mean((np.asarray(y) - np.asarray(yh)) ** 2))

def pm_egyenletes(n, s):
    u = np.empty(n)
    for i in range(n): s = (16807 * s) % 2147483647; u[i] = s / 2147483647
    return u, s

def pm_normal(n, s):
    m = (n + 1) // 2; u, s = pm_egyenletes(2 * m, s); u1, u2 = u[0::2], u[1::2]; r = np.sqrt(-2 * np.log(u1))
    z = np.empty(2 * m); z[0::2] = r * np.cos(2 * np.pi * u2); z[1::2] = r * np.sin(2 * np.pi * u2)
    return z[:n], s


def holt_winters(y, m, alfa, beta, gamma, h):
    n = len(y); l = y[:m].mean(); b = (y[m:2 * m].mean() - y[:m].mean()) / m
    if beta is None: b, beta = 0.0, 0.0
    s = y[:m] - l; yh = np.full(n + h, np.nan); sse = 0.0; L = np.full(n, np.nan); Bt = np.full(n, np.nan)
    for t in range(m, n):
        j = t % m; yh[t] = l + b + s[j]; e = y[t] - yh[t]; sse += e * e
        lo, bo = l, b
        l = alfa * (y[t] - s[j]) + (1 - alfa) * (lo + bo); b = beta * (l - lo) + (1 - beta) * bo
        s[j] = gamma * (y[t] - lo - bo) + (1 - gamma) * s[j]; L[t], Bt[t] = l, b
    for k in range(1, h + 1): yh[n + k - 1] = l + k * b + s[(n + k - 1) % m]
    return yh, sse, L, Bt

def acf_pacf(y, K):
    y = y - y.mean(); c0 = np.sum(y ** 2); r = np.array([np.sum(y[:-k] * y[k:]) / c0 for k in range(1, K + 1)])
    phi = np.zeros(K); a = np.array([r[0]]); phi[0] = r[0]
    for k in range(2, K + 1):
        pk = (r[k - 1] - a @ r[k - 2::-1]) / (1 - a @ r[:k - 1]); a = np.r_[a - pk * a[::-1], pk]; phi[k - 1] = pk
    return r, phi

def ar_illeszt(y, p):
    n = len(y); A = np.column_stack([np.ones(n - p)] + [y[p - k:n - k] for k in range(1, p + 1)]); yv = y[p:]
    b = np.linalg.lstsq(A, yv, rcond=None)[0]; return b[0], b[1:], np.mean((yv - A @ b) ** 2), A, yv

# %% [markdown]
# ## Adat: napi gőzfogyasztás (szimulált)

# %%
n = 210; t = np.arange(1, n + 1); Sv = np.array([8, 6, 4, 3, 1, -10, -12.])
z, _ = pm_normal(n, 2024); e = np.zeros(n); e[0] = 2 * z[0]
for k in range(1, n): e[k] = 0.5 * e[k - 1] + 2 * z[k]
gozfogy = 120 + 0.05 * t + Sv[(t - 1) % 7] + e
ntr = 182; ytr, yte = gozfogy[:ntr], gozfogy[ntr:]

# %% [markdown]
# ## 9.1. példa – klasszikus additív felbontás

# %%
m = 7; T = np.full(ntr, np.nan)
for k in range(3, ntr - 3): T[k] = ytr[k - 3:k + 4].mean()
d = ytr - T; Sidx = np.array([np.nanmean(d[j::m]) for j in range(m)]); Sidx -= Sidx.mean()
S = Sidx[np.arange(ntr) % m]; R = ytr - T - S
print("szezonális indexek (H K Sz Cs P Szo V): " + "".join(f"{v:+.2f} " for v in Sidx))
print(f"trend: {T[3]:.2f} (4. nap) -> {T[ntr-4]:.2f} (179. nap); maradék szórása {np.nanstd(R, ddof=1):.3f}")
r, _ = acf_pacf(R[3:ntr - 3], 3); print("a maradék autokorrelációja (1-3): " + "".join(f"{v:.3f} " for v in r))

# %% [markdown]
# ## 9.2. példa – Holt–Winters

# %%
rac = np.round(np.arange(1, 20) * 0.05, 2); best = [np.inf, 0, 0, 0]
for a in rac:
    for b in [0, 0.01, 0.02, 0.05, 0.1]:
        for g in [0, 0.05, 0.1, 0.2, 0.3]:
            sse = holt_winters(ytr, m, a, b, g, 0)[1]
            if sse < best[0]: best = [sse, a, b, g]
yh, _, L, Bt = holt_winters(ytr, m, best[1], best[2], best[3], 28)
print(f"Holt-Winters (additív): alfa = {best[1]:.2f}, beta = {best[2]:.2f}, gamma = {best[3]:.2f}; egylépéses RMSE (tanító) = {np.sqrt(best[0]/(ntr-m)):.3f}")
print(f"utolsó szint {L[-1]:.2f}, trend {Bt[-1]:.4f} t/nap/nap")
ses = []
for a in rac:
    l = ytr[0]; s2 = 0.0
    for k in range(1, ntr): s2 += (ytr[k] - l) ** 2; l = a * ytr[k] + (1 - a) * l
    ses.append(s2)
ia = int(np.argmin(ses)); l = ytr[0]
for k in range(1, ntr): l = rac[ia] * ytr[k] + (1 - rac[ia]) * l
print(f"4 hetes előrejelzés RMSE: naiv {rmse_(yte, ytr[-1]):.2f}, szezonális naiv {rmse_(yte, np.tile(ytr[-7:], 4)):.2f}, átlag {rmse_(yte, ytr.mean()):.2f}, "
      f"SES (alfa = {rac[ia]:.2f}) {rmse_(yte, l):.2f}, Holt-Winters {rmse_(yte, yh[ntr:]):.2f}")
plt.plot(t, gozfogy, "k.-"); plt.plot(t[m:ntr], yh[m:ntr]); plt.plot(t[ntr:], yh[ntr:], "r"); plt.xlim(120, 210); plt.show()

# %% [markdown]
# ## 9.3. példa – AR-modellek a debutanizeren

# %%
yb = pd.read_csv(adat + "debutanizer.csv").to_numpy()[:, 7]; nb = len(yb); h = nb // 2
r, ph = acf_pacf(yb[:h], 10)
print("ACF (1-5):  " + "".join(f"{v:.3f} " for v in r[:5])); print("PACF (1-5): " + "".join(f"{v:+.3f} " for v in ph[:5]))
print(f"{'p':3s} {'szigma':>9s} {'AIC':>9s} {'BIC':>9s}"); aic = np.zeros(10)
for p in range(1, 11):
    _, _, s2, A, _ = ar_illeszt(yb[10 - p:h], p); N = len(A)
    aic[p - 1] = N * np.log(s2) + 2 * (p + 1); bic = N * np.log(s2) + np.log(N) * (p + 1)
    if p in (1, 2, 3, 4, 5, 8, 10): print(f"{p:<3d} {np.sqrt(s2):9.5f} {aic[p-1]:9.1f} {bic:9.1f}")
pa = int(np.argmin(aic)) + 1; c, phi, _, _, _ = ar_illeszt(yb[:h], pa)
yh1 = np.array([c + phi @ yb[k - 1::-1][:pa] for k in range(h, nb)])
print(f"AIC szerint p = {pa}; egylépéses teszt RMSE: AR {rmse_(yb[h:], yh1):.4f}, naiv (y(t-1)) {rmse_(yb[h:], yb[h-1:-1]):.4f}")
eh = []
for hh in [1, 5, 10, 20]:
    err = []
    for k in range(h, nb - hh + 1):
        v = list(yb[k - pa:k])
        for _ in range(hh): v.append(c + phi @ np.array(v[::-1][:pa]))
        err.append(v[-1] - yb[k + hh - 1])
    eh.append(np.sqrt(np.mean(np.square(err))))
print("h lépéses előrejelzés RMSE (h = 1, 5, 10, 20): " + "".join(f"{v:.4f} " for v in eh) + f"; a teszt szórása {yb[h:].std(ddof=1):.4f}")

# %% [markdown]
# ## 9.4. példa – ARX-modell: a bemenetek és a késleltetett mérés együtt

# %%
Ub = pd.read_csv(adat + "debutanizer.csv").to_numpy()[:, :7]; kesl = [0, 5, 10, 15, 20]; Hx = [1, 5, 10, 14, 20]; hs = 20 + (nb - 20) // 2; E4 = np.zeros((5, 4))
print(f"{'h':3s} {'naiv':>8s} {'AR':>8s} {'FIR':>8s} {'ARX':>8s} {'R2(ARX)':>8s}")
for i, hh in enumerate(Hx):
    t = np.arange(22, nb + 1) - 1; ta = t + 1 <= hs; te = ~ta                      # 0-alapú indexek
    Fu = np.hstack([Ub[t - l] for l in kesl]); Fy = np.c_[yb[t - hh], yb[t - hh - 1]]
    E4[i, 0] = rmse_(yb[t[te]], yb[t[te] - hh])
    for j, F in enumerate([Fy, Fu, np.c_[Fu, Fy]]):
        A = np.c_[np.ones(len(t)), F]; b = np.linalg.lstsq(A[ta], yb[t[ta]], rcond=None)[0]; yh = A[te] @ b
        E4[i, j + 1] = rmse_(yb[t[te]], yh)
    R2 = 1 - np.sum((yb[t[te]] - yh) ** 2) / np.sum((yb[t[te]] - yb[t[te]].mean()) ** 2)
    print(f"{hh:<3d} " + " ".join(f"{e:8.4f}" for e in E4[i]) + f" {R2:8.3f}")
for j, (nv, st) in enumerate([("naiv", "k:o"), ("AR", "b-s"), ("FIR", "g-^"), ("ARX", "r-d")]): plt.plot(Hx, E4[:, j], st, label=nv)
plt.xlabel("h (a mérés késése, minta)"); plt.ylabel("teszt RMSE"); plt.legend(); plt.grid(); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
el = np.array([2354.34, 2379.71, 2318.52, 2468.99, 2386.09, 2569.47, 2575.72])
print("9.1: 5-MA (1991, 1992, 1993): " + "".join(f"{el[i:i+5].mean():.2f} " for i in range(3)))
ys = [10, 12, 11, 13, 15]; l = 10.0; f = []
for v in ys: f.append(l); l = 0.5 * v + 0.5 * l
print("9.2: SES (alfa = 0.5, l0 = 10): egylépéses becslések " + "".join(f"{v:.3f} " for v in f) + f"; következő {l:.4f}")
yd = np.array([3, 5, 9, 15, 23, 33])
print("9.3: (1-B)y = " + "".join(f"{v:g} " for v in np.diff(yd)) + "; (1-B)^2 y = " + "".join(f"{v:g} " for v in np.diff(yd, 2)))
print(f"9.4: AR(1) y = 18 - 0.8 y(t-1): átlag {18/1.8:.3f}; AR(2) y = 8 - 1.3 y(t-1) - 0.7 y(t-2): átlag {8/3:.3f}, |gyökök| " + "".join(f"{v:.4f} " for v in np.abs(np.roots([1, 1.3, 0.7]))))
Rg = np.c_[np.ones(n - 7), gozfogy[:n - 7]]; bs = np.linalg.lstsq(Rg[:ntr - 7], gozfogy[7:ntr], rcond=None)[0]
print(f"9.5: y(t) = a + b y(t-7) a gőzfogyasztásra: a = {bs[0]:.2f}, b = {bs[1]:.3f}; egylépéses (7 napos) teszt RMSE {rmse_(gozfogy[ntr:], Rg[ntr-7:] @ bs):.2f}")
