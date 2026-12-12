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
# # II. kötet, 4. fejezet – Regressziós technikák
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch04/fejezet04_peldak.m`) Python-változata.* A módszereket
# (LASSO koordinátánkénti csökkentéssel, regressziós fa, kNN, bagging determinisztikus mintavétellel) a MATLAB-kóddal
# azonos módon, saját függvényekkel valósítjuk meg, így az eredmények egyeznek. A scikit-learn megfelelői:
# `LinearRegression`, `Ridge`, `Lasso`, `KNeighborsRegressor`, `DecisionTreeRegressor`, `RandomForestRegressor`.

# %%
import numpy as np, pandas as pd, itertools
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"

def rmse_(y, yh): return np.sqrt(np.mean((y - yh) ** 2))

def regr_metrika(y, yh, K=None):
    e = y - yh; n = len(y); m = {"SSE": np.sum(e**2), "SST": np.sum((y - y.mean())**2)}
    m["R2"] = 1 - m["SSE"] / m["SST"]
    m["R2korr"] = 1 - (1 - m["R2"]) * (n - 1) / (n - K) if K else np.nan
    m["MAE"] = np.mean(np.abs(e)); m["MSE"] = np.mean(e**2); m["RMSE"] = np.sqrt(m["MSE"])
    return m

def polijellemzo(Z, d):
    m = Z.shape[1]
    E = [e for k in range(d + 1) for e in itertools.product(range(k, -1, -1), repeat=m) if sum(e) == k]
    return np.column_stack([np.prod(Z ** np.array(e), axis=1) for e in E])

def lasso_cd(Z, y, lam, w0=None, tol=1e-7, maxit=100000):
    n, p = Z.shape; w = np.zeros(p) if w0 is None else w0.copy(); r = y - Z @ w; c = (Z**2).sum(0) / n
    for it in range(maxit):
        dmax = 0.0
        for j in range(p):
            wj = w[j]; rho = Z[:, j] @ r / n + c[j] * wj
            w[j] = np.sign(rho) * max(abs(rho) - lam, 0.0) / c[j]
            if w[j] != wj: r -= Z[:, j] * (w[j] - wj); dmax = max(dmax, abs(w[j] - wj))
        if dmax < tol: break
    return w

def ridge_illeszt(Z, y, lam):
    w0 = y.mean(); return np.linalg.solve(Z.T @ Z + lam * np.eye(Z.shape[1]), Z.T @ (y - w0)), w0

def cv_regularizalt(X, y, lams, modszer, nfold):
    """Blokkos CV; modszer: 'ridge', 'lasso' vagy 'relax' (LASSO-kiválasztás + OLS). Vissza: RMSE, W, SE(MSE)."""
    n = len(y); f = np.floor(np.arange(n) * nfold / n).astype(int); sse = np.zeros((len(lams), nfold)); nv = np.zeros(nfold)
    for h in range(nfold):
        t, v = f != h, f == h; nv[h] = v.sum()
        mu, sd = X[t].mean(0), X[t].std(0, ddof=1); Zt, Zv = (X[t] - mu) / sd, (X[v] - mu) / sd; w = None
        for i, lam in enumerate(lams):
            if modszer == "ridge": w, w0 = ridge_illeszt(Zt, y[t], lam); yh = w0 + Zv @ w
            else:
                w0 = y[t].mean(); w = lasso_cd(Zt, y[t] - w0, lam, w); yh = w0 + Zv @ w
                if modszer == "relax" and np.any(w != 0):
                    S = w != 0; b = np.linalg.lstsq(np.c_[np.ones(t.sum()), Zt[:, S]], y[t], rcond=None)[0]
                    yh = np.c_[np.ones(v.sum()), Zv[:, S]] @ b
            sse[i, h] = np.sum((y[v] - yh) ** 2)
    Z = (X - X.mean(0)) / X.std(0, ddof=1); W = np.zeros((X.shape[1], len(lams))); w = None
    for i, lam in enumerate(lams):
        w = ridge_illeszt(Z, y, lam)[0] if modszer == "ridge" else lasso_cd(Z, y - y.mean(), lam, w)
        W[:, i] = w
    return np.sqrt(sse.sum(1) / n), W, (sse / nv).std(1, ddof=1) / np.sqrt(nfold)

def fa_epit(X, y, maxmely, minlevel):
    T = [[0, 0.0, 0, 0, 0.0]]; verem = [(np.arange(len(y)), 0, 0)]
    while verem:
        idx, d, k = verem.pop(); yk = y[idx]; n = len(idx); T[k][4] = yk.mean()
        if d >= maxmely or n < 2 * minlevel: continue
        sse0 = np.sum((yk - yk.mean()) ** 2); legjobb = sse0; jl = -1
        for j in range(X.shape[1]):
            o = np.argsort(X[idx, j], kind="stable"); xs = X[idx[o], j]; ys = yk[o]
            c1, c2 = np.cumsum(ys), np.cumsum(ys**2); p = np.arange(minlevel, n - minlevel + 1)
            S1l, S2l = c1[p - 1], c2[p - 1]; S1r, S2r = c1[-1] - S1l, c2[-1] - S2l
            sse = S2l - S1l**2 / p + S2r - S1r**2 / (n - p)
            sse[~(xs[p - 1] < xs[p])] = np.inf
            i = int(np.argmin(sse))
            if sse[i] < legjobb - 1e-12 * sse0:
                legjobb = sse[i]; jl = j; pl = p[i]; t = (xs[pl - 1] + xs[pl]) / 2; L = idx[o[:pl]]; R = idx[o[pl:]]
        if jl < 0: continue
        kl = len(T); kr = kl + 1; T += [[0, 0.0, 0, 0, 0.0], [0, 0.0, 0, 0, 0.0]]
        T[k][:4] = [jl + 1, t, kl, kr]
        verem.append((R, d + 1, kr)); verem.append((L, d + 1, kl))
    return np.array(T)

def fa_becsul(T, X):
    out = np.empty(len(X))
    for i, x in enumerate(X):
        k = 0
        while T[k, 0] > 0: k = int(T[k, 2]) if x[int(T[k, 0]) - 1] < T[k, 1] else int(T[k, 3])
        out[i] = T[k, 4]
    return out

def knn_szomszedok(Zt, Zq, kmax):
    return np.array([np.argsort(np.sum((Zt - z) ** 2, axis=1), kind="stable")[:kmax] for z in Zq])

def pm_minta(N, s):
    idx = np.empty(N, dtype=int)
    for i in range(N):
        s = (16807 * s) % 2147483647; idx[i] = int(s / 2147483647 * N)
    return idx, s

# %% [markdown]
# ## 4.1. példa – többváltozós lineáris regresszió (CCPP)

# %%
C = pd.read_csv(adat + "ccpp.csv").to_numpy(); X, y = C[:, :4], C[:, 4]; n = len(y)
te = np.arange(1, n + 1) % 4 == 0; tr = ~te
A = np.c_[np.ones(n), X]
b = np.linalg.lstsq(A[tr], y[tr], rcond=None)[0]
print(f"tanító: {tr.sum()}, teszt: {te.sum()} minta")
print("PE = {:.2f} {:+.4f} AT {:+.4f} V {:+.4f} AP {:+.4f} RH  [MW]".format(*b))
print("standardizált együtthatók (MW/szórás): " + " ".join(f"{v:+.2f}" for v in b[1:] * X[tr].std(0, ddof=1)))
mtr, mte = regr_metrika(y[tr], A[tr] @ b, 5), regr_metrika(y[te], A[te] @ b, 5)
print(f"{'halmaz':8s} {'R2':>7s} {'R2korr':>7s} {'MAE':>7s} {'RMSE':>7s}")
for nev, m in (("tanító", mtr), ("teszt", mte)):
    print(f"{nev:8s} {m['R2']:7.4f} {m['R2korr']:7.4f} {m['MAE']:7.3f} {m['RMSE']:7.3f}")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(y[te], A[te] @ b, ".", ms=3); ax[0].plot([420, 500], [420, 500], "k-"); ax[0].set(xlabel="mért PE [MW]", ylabel="becsült PE [MW]")
ax[1].plot(X[te, 0], y[te] - A[te] @ b, ".", ms=3); ax[1].set(xlabel="AT [°C]", ylabel="maradék [MW]"); plt.show()

# %% [markdown]
# ## 4.2. példa – polinomiális bázisfüggvények és túltanulás

# %%
mu, sd = X[tr].mean(0), X[tr].std(0, ddof=1); Z = (X - mu) / sd
itr = np.flatnonzero(tr); kis = itr[:40]
print(f"{'fok':4s} {'K':>4s} {'tan. (6426)':>12s} {'teszt':>12s} {'tan. (40)':>12s} {'teszt':>12s}")
E2 = np.zeros((3, 4))
for d in range(1, 4):
    P = polijellemzo(Z, d)
    w = np.linalg.lstsq(P[tr], y[tr], rcond=None)[0]; wk = np.linalg.lstsq(P[kis], y[kis], rcond=None)[0]
    E2[d - 1] = [rmse_(y[tr], P[tr] @ w), rmse_(y[te], P[te] @ w), rmse_(y[kis], P[kis] @ wk), rmse_(y[te], P[te] @ wk)]
    print(f"{d:<4d} {P.shape[1]:4d} " + " ".join(f"{v:12.3f}" for v in E2[d - 1]))

# %% [markdown]
# ## 4.3. példa – gradiens módszer

# %%
Atr = np.c_[np.ones(tr.sum()), Z[tr]]; yt = y[tr]; N = len(yt)
wLS = np.linalg.lstsq(Atr, yt, rcond=None)[0]; JLS = np.mean((Atr @ wLS - yt) ** 2) / 2
lam = np.linalg.eigvalsh(Atr.T @ Atr / N)
print("a Hesse-mátrix sajátértékei: " + "".join(f"{v:.4f} " for v in lam) + f"; alfa_max = 2/lambda_max = {2/lam.max():.4f}")
Jt = []
for a in [0.01, 0.1, 0.5, 0.9]:
    w = np.zeros(5); J = []
    for k in range(1, 2001):
        g = Atr.T @ (Atr @ w - yt) / N; w = w - a * g; J.append(np.mean((Atr @ w - yt) ** 2) / 2)
        if np.linalg.norm(g) < 1e-6 or J[-1] > 1e10: break
    Jt.append(np.array(J))
    if J[-1] > 1e10: print(f"alfa = {a:.2f}: {k:4d} lépés után divergál (J = {J[-1]:.1e})")
    else: print(f"alfa = {a:.2f}: {k:4d} lépés, J = {J[-1]:.4f} (J_LS = {JLS:.4f}), max|w - w_LS| = {np.abs(w - wLS).max():.1e}")
for J, a in zip(Jt, [0.01, 0.1, 0.5, 0.9]): plt.semilogy(J - JLS + 1e-12, label=f"alfa = {a}")
plt.ylim(1e-10, 1e6); plt.legend(); plt.xlabel("iteráció"); plt.show()

# %% [markdown]
# ## 4.4. példa – ridge és LASSO (desztillációs torony)

# %%
Dd = pd.read_csv(adat + "distillation-tower.csv"); nevek = list(Dd.columns[1:-1])
Xd = Dd.iloc[:, 1:-1].to_numpy(); yd = Dd["VapourPressure"].to_numpy(); nd = len(yd)
trd = np.arange(1, nd + 1) <= 177; ted = ~trd
mud, sdd = Xd[trd].mean(0), Xd[trd].std(0, ddof=1); Zd = (Xd - mud) / sdd
bo = np.linalg.lstsq(np.c_[np.ones(trd.sum()), Zd[trd]], yd[trd], rcond=None)[0]
print(f"OLS (26 bemenet): teszt RMSE = {rmse_(yd[ted], np.c_[np.ones(ted.sum()), Zd[ted]] @ bo):.3f}, max |b_j| = {np.abs(bo[1:]).max():.0f}")
lr = np.logspace(-2, 3, 26)
cvr, Wr, _ = cv_regularizalt(Xd[trd], yd[trd], lr, "ridge", 5); ir = int(np.argmin(cvr)); w, w0 = ridge_illeszt(Zd[trd], yd[trd], lr[ir])
print(f"ridge: lambda = {lr[ir]:.3g} (CV-RMSE = {cvr[ir]:.3f}), teszt RMSE = {rmse_(yd[ted], w0 + Zd[ted] @ w):.3f}, max |w_j| = {np.abs(w).max():.2f}")
ll = np.logspace(0.5, -2, 11)
cvl, Wl, _ = cv_regularizalt(Xd[trd], yd[trd], ll, "lasso", 5); il = int(np.argmin(cvl)); w0 = yd[trd].mean()
wl = lasso_cd(Zd[trd], yd[trd] - w0, ll[il])
print(f"LASSO: lambda = {ll[il]:.3g} (CV-RMSE = {cvl[il]:.3f}), teszt RMSE = {rmse_(yd[ted], w0 + Zd[ted] @ wl):.3f}, {np.count_nonzero(wl)} nemnulla együttható:")
print("  " + ", ".join(np.array(nevek)[wl != 0]))
cvx, _, sex = cv_regularizalt(Xd[trd], yd[trd], ll, "relax", 5); im = int(np.argmin(cvx))
i1 = int(np.argmax(cvx ** 2 <= cvx[im] ** 2 + sex[im])); S = Wl[:, i1] != 0
bx = np.linalg.lstsq(np.c_[np.ones(trd.sum()), Zd[trd][:, S]], yd[trd], rcond=None)[0]
print(f"relaxed LASSO: CV-minimum lambda = {ll[im]:.3g} (CV-RMSE = {cvx[im]:.3f}, SE(MSE) = {sex[im]:.2f}); 1-SE szabály: lambda = {ll[i1]:.3g} (CV-RMSE = {cvx[i1]:.3f})")
print(f"  {S.sum()} változó: " + ", ".join(np.array(nevek)[S]) + f"; teszt RMSE = {rmse_(yd[ted], np.c_[np.ones(ted.sum()), Zd[ted][:, S]] @ bx):.3f}")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].semilogx(lr, Wr.T); ax[0].axvline(lr[ir], color="k", ls="--"); ax[0].set(ylim=(-6, 6), title="ridge")
ax[1].semilogx(ll, Wl.T); ax[1].axvline(ll[il], color="k", ls="--"); ax[1].set(ylim=(-6, 6), title="LASSO"); plt.show()

# %% [markdown]
# ## 4.5. példa – kNN, regressziós fa, bagging

# %%
I = knn_szomszedok(Z[tr], Z[te], 50)
print("kNN  k = 1, 3, 5, 10, 20, 50: teszt RMSE =" + "".join(f" {rmse_(y[te], yt[I[:, :k]].mean(1)):.3f}" for k in [1, 3, 5, 10, 20, 50]))
print(f"{'fa mélység':10s} {'csomó':>7s} {'levél':>7s} {'tan. RMSE':>10s} {'teszt RMSE':>10s}")
melyseg = [2, 4, 6, 8, 10, 15]; E5 = np.zeros((6, 2))
for i, d in enumerate(melyseg):
    T = fa_epit(X[tr], yt, d, 5)
    E5[i] = [rmse_(yt, fa_becsul(T, X[tr])), rmse_(y[te], fa_becsul(T, X[te]))]
    print(f"{d:<10d} {len(T):7d} {int((T[:, 0] == 0).sum()):7d} {E5[i, 0]:10.3f} {E5[i, 1]:10.3f}")
s = 1; Pb = np.zeros(te.sum()); Eb = np.zeros(30)
for m in range(30):
    ib, s = pm_minta(N, s); T = fa_epit(X[itr[ib]], yt[ib], 15, 5)
    Pb += fa_becsul(T, X[te]); Eb[m] = rmse_(y[te], Pb / (m + 1))
print(f"bagging (30 fa, mélység 15): teszt RMSE = {Eb[-1]:.3f}")
nu, M = 0.3, 200; va = np.arange(1, N + 1) % 5 == 0; ta = ~va; Xt = X[tr]      # gradiens boosting
Fv = np.full(N, yt[ta].mean()); Ev = np.zeros(M)
for m in range(M):
    T = fa_epit(Xt[ta], yt[ta] - Fv[ta], 6, 5); Fv += nu * fa_becsul(T, Xt); Ev[m] = rmse_(yt[va], Fv[va])
print("boosting (mélység 6, nu = 0,3), validációs RMSE 10, 50, 100, 200 fával: " + "".join(f"{Ev[i]:.3f} " for i in [9, 49, 99, 199]))
F = np.full(N, yt.mean()); Ft = np.full(te.sum(), yt.mean()); Egb = np.zeros(M)
for m in range(M):
    T = fa_epit(Xt, yt - F, 6, 5); F += nu * fa_becsul(T, Xt); Ft += nu * fa_becsul(T, X[te]); Egb[m] = rmse_(y[te], Ft)
print(f"boosting (200 fa): tanító RMSE = {rmse_(yt, F):.3f}, teszt RMSE = {Egb[-1]:.3f} (R2 = {1 - np.sum((y[te] - Ft) ** 2) / np.sum((y[te] - y[te].mean()) ** 2):.4f})")
plt.plot(range(1, 31), Eb, "g", label="bagging, teszt"); plt.plot(range(1, M + 1), Egb, "m", label="boosting, teszt")
plt.plot(range(1, M + 1), Ev, "m:", label="boosting, validációs"); plt.ylim(3, 5); plt.xlabel("fák száma"); plt.ylabel("RMSE [MW]"); plt.legend(); plt.show()

# %% [markdown]
# ## 4.6. példa – dinamikus soft sensor (debutanizer)

# %%
B = pd.read_csv(adat + "debutanizer.csv").to_numpy(); U, yb = B[:, :7], B[:, 7]; nb = len(yb)
for kesl in ([0], [0, 5, 10, 15, 20]):
    L = max(kesl); F = np.hstack([U[L - l:nb - l] for l in kesl]); yy = yb[L:]; m = len(yy); h = m // 2
    Ab = np.c_[np.ones(m), F]; bb = np.linalg.lstsq(Ab[:h], yy[:h], rcond=None)[0]
    mt, mv = regr_metrika(yy[:h], Ab[:h] @ bb), regr_metrika(yy[h:], Ab[h:] @ bb)
    ks = "[" + " ".join(map(str, kesl)) + "]" if len(kesl) > 1 else str(kesl[0])
    print(f"késleltetések {ks:16s} {F.shape[1]:2d} bemenet: tanító RMSE {mt['RMSE']:.4f}, teszt RMSE {mv['RMSE']:.4f}, teszt R2 {mv['R2']:+.3f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
for a in [0.8, 1.0, 1.1]:
    x = -4.0; xs = []
    for k in range(30): x = x - a * 2 * x; xs.append(x)
    print(f"4.1: alfa = {a:.1f}: x1..x5 = " + "".join(f"{v:.4g} " for v in xs[:5]) + f", x30 = {xs[-1]:.4g}")
b1 = np.linalg.lstsq(A[tr, :2], y[tr], rcond=None)[0]
m1, m1t = regr_metrika(y[tr], A[tr, :2] @ b1, 2), regr_metrika(y[te], A[te, :2] @ b1)
print(f"4.2: csak AT: PE = {b1[0]:.2f} {b1[1]:+.4f} AT; R2 = {m1['R2']:.4f}, R2korr = {m1['R2korr']:.4f}, teszt RMSE = {m1t['RMSE']:.3f}")
fk = np.arange(N) % 5; kk = [1, 3, 5, 10, 20, 50]; sk = np.zeros(len(kk))
for h in range(5):
    Ih = knn_szomszedok(Z[itr[fk != h]], Z[itr[fk == h]], 50); yh = yt[fk != h]
    for j, k in enumerate(kk): sk[j] += np.sum((yt[fk == h] - yh[Ih[:, :k]].mean(1)) ** 2)
j = int(np.argmin(sk))
print(f"4.3: kNN 5-szörös CV-RMSE (k = [{' '.join(map(str, kk))}]): " + "".join(f"{v:.3f} " for v in np.sqrt(sk / N))
      + f" -> k = {kk[j]}, teszt RMSE = {rmse_(y[te], yt[I[:, :kk[j]]].mean(1)):.3f}")
w03 = lasso_cd(Zd[trd], yd[trd] - yd[trd].mean(), 0.3); sel = np.flatnonzero(w03)
br = np.linalg.lstsq(np.c_[np.ones(trd.sum()), Zd[trd][:, sel]], yd[trd], rcond=None)[0]
print(f"4.4: LASSO lambda = 0.3: {', '.join(np.array(nevek)[sel])}; teszt RMSE {rmse_(yd[ted], yd[trd].mean() + Zd[ted] @ w03):.3f}; "
      f"OLS ugyanezekkel: {rmse_(yd[ted], np.c_[np.ones(ted.sum()), Zd[ted][:, sel]] @ br):.3f}")
print("4.5: bagging teszt RMSE 1, 5, 10, 20, 30 fával: " + "".join(f"{Eb[i]:.3f} " for i in [0, 4, 9, 19, 29]))
