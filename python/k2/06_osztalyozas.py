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
# # II. kötet, 6. fejezet – Osztályozás
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch06/fejezet06_peldak.m`) Python-változata.* A logisztikus regresszió
# (IRLS), az LDA, a naiv Bayes, a kNN és az osztályozó fa saját, a MATLAB-kóddal azonos függvényekkel készül; a
# scikit-learn megfelelői: `LogisticRegression`, `LinearDiscriminantAnalysis`, `GaussianNB`, `KNeighborsClassifier`,
# `DecisionTreeClassifier`, `RandomForestClassifier`, `AdaBoostClassifier`.

# %%
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})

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

def logreg_irls(A, y, lam=1e-2, nit=25):
    m = A.shape[1]; b = np.zeros(m); R = lam * np.eye(m); R[0, 0] = 0
    for _ in range(nit):
        p = 1 / (1 + np.exp(-A @ b)); W = p * (1 - p)
        b = b + np.linalg.solve(A.T @ (A * W[:, None]) + R, A.T @ (y - p) - R @ b)
    return b

def fa_osztaly_epit(X, y, C, maxmely, minlevel):
    T = [[0, 0.0, 0, 0, 0]]; verem = [(np.arange(len(y)), 0, 0)]
    while verem:
        idx, d, k = verem.pop(); yk = y[idx]; n = len(idx); cnt = np.bincount(yk - 1, minlength=C)
        T[k][4] = int(np.argmax(cnt)) + 1; G0 = n * (1 - np.sum((cnt / n) ** 2))
        if d >= maxmely or n < 2 * minlevel or cnt.max() == n: continue
        legjobb = G0; jl = -1
        for j in range(X.shape[1]):
            o = np.argsort(X[idx, j], kind="stable"); xs = X[idx[o], j]
            Y1 = np.zeros((n, C)); Y1[np.arange(n), yk[o] - 1] = 1; cl = np.cumsum(Y1, 0)
            p = np.arange(minlevel, n - minlevel + 1); L = cl[p - 1]; R = cl[-1] - L
            G = p * (1 - np.sum((L / p[:, None]) ** 2, 1)) + (n - p) * (1 - np.sum((R / (n - p)[:, None]) ** 2, 1))
            G[~(xs[p - 1] < xs[p])] = np.inf; i = int(np.argmin(G))
            if G[i] < legjobb - 1e-12 * max(G0, 1):
                legjobb = G[i]; jl = j; pl = p[i]; t = (xs[pl - 1] + xs[pl]) / 2; Li = idx[o[:pl]]; Ri = idx[o[pl:]]
        if jl < 0: continue
        kl = len(T); kr = kl + 1; T += [[0, 0.0, 0, 0, 0], [0, 0.0, 0, 0, 0]]; T[k][:4] = [jl + 1, t, kl, kr]
        verem.append((Ri, d + 1, kr)); verem.append((Li, d + 1, kl))
    return np.array(T, dtype=float)

def fa_becsul(T, X):
    out = np.empty(len(X))
    for i, x in enumerate(X):
        k = 0
        while T[k, 0] > 0: k = int(T[k, 2]) if x[int(T[k, 0]) - 1] < T[k, 1] else int(T[k, 3])
        out[i] = T[k, 4]
    return out.astype(int)

def knn_szomszedok(Zt, Zq, kmax):
    return np.array([np.argsort(np.sum((Zt - z) ** 2, axis=1), kind="stable")[:kmax] for z in Zq])

def knn_osztaly(I, ytr, k, C):
    c = np.empty(len(I), dtype=int)
    for i, r in enumerate(I):
        yk = ytr[r[:k]]; cnt = np.bincount(yk - 1, minlength=C); c[i] = next(v for v in yk if cnt[v - 1] == cnt.max())
    return c

def roc_auc(p, y):
    o = np.argsort(-p, kind="stable"); ys = y[o]
    tpr = np.r_[0, np.cumsum(ys) / ys.sum()]; fpr = np.r_[0, np.cumsum(1 - ys) / (1 - ys).sum()]
    return fpr, tpr, np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2)

# %% [markdown]
# ## 6.1. példa – logisztikus regresszió: termékminőség

# %%
s = 777
Xa, s = cstr_adatok(500, "", s); Xb, s = cstr_adatok(500, "", s)
ya = (Xa[:, 5] <= 0.6).astype(float); yb = (Xb[:, 5] <= 0.6).astype(float)
mu, sd = Xa[:, :4].mean(0), Xa[:, :4].std(0, ddof=1)
Aa = np.c_[np.ones(500), (Xa[:, :4] - mu) / sd]; Ab = np.c_[np.ones(500), (Xb[:, :4] - mu) / sd]
b = logreg_irls(Aa, ya)
print(f"jó termék aránya: tanító {ya.mean():.3f}, teszt {yb.mean():.3f}")
print("b = " + "".join(f"{v:+.3f} " for v in b) + "(konstans, F, cAf, Tf, Tc; standardizált bemenetek)")
p = 1 / (1 + np.exp(-Ab @ b)); yh = p >= 0.5
TP, FP = np.sum(yh & (yb == 1)), np.sum(yh & (yb == 0)); FN, TN = np.sum(~yh & (yb == 1)), np.sum(~yh & (yb == 0))
print(f"keveredési mátrix (teszt): TP = {TP}, FP = {FP}, FN = {FN}, TN = {TN}")
print(f"pontosság {(TP+TN)/500:.3f}, precizitás {TP/(TP+FP):.3f}, felidézés {TP/(TP+FN):.3f}, F1 {2*TP/(2*TP+FP+FN):.3f}, specificitás {TN/(TN+FP):.3f}")
fpr, tpr, auc = roc_auc(p, yb); print(f"AUC = {auc:.4f}")
plt.plot(fpr, tpr); plt.plot([0, 1], [0, 1], "k:"); plt.title(f"ROC (AUC = {auc:.3f})"); plt.show()

# %% [markdown]
# ## 6.2. példa – hibadiagnosztika öt osztályozóval

# %%
osztaly = ["", "hutes", "szenzor", "katalizator", "betap"]; nev = ["normál", "hűtés", "szenzor", "katalizátor", "betáplálás"]; C = 5
Xtr, ytr, Xte, yte = [], [], [], []
for c, h in enumerate(osztaly, 1): X, s = cstr_adatok(200, h, s); Xtr.append(X); ytr += [c] * 200
for c, h in enumerate(osztaly, 1): X, s = cstr_adatok(100, h, s); Xte.append(X); yte += [c] * 100
Xtr, Xte, ytr, yte = np.vstack(Xtr), np.vstack(Xte), np.array(ytr), np.array(yte)
m, sd = Xtr.mean(0), Xtr.std(0, ddof=1); Ztr, Zte = (Xtr - m) / sd, (Xte - m) / sd
P = np.column_stack([1 / (1 + np.exp(-np.c_[np.ones(500), Zte] @ logreg_irls(np.c_[np.ones(1000), Ztr], (ytr == c).astype(float)))) for c in range(1, C + 1)])
c1 = P.argmax(1) + 1
mk = np.array([Ztr[ytr == c].mean(0) for c in range(1, C + 1)])
S = sum((Ztr[ytr == c] - mk[c - 1]).T @ (Ztr[ytr == c] - mk[c - 1]) for c in range(1, C + 1)) / (1000 - C)
c2 = (Zte @ np.linalg.solve(S, mk.T) - 0.5 * np.sum(np.linalg.solve(S, mk.T).T * mk, 1)).argmax(1) + 1
L = np.column_stack([np.sum(-0.5 * np.log(Ztr[ytr == c].var(0, ddof=1)) - (Zte - mk[c - 1]) ** 2 / (2 * Ztr[ytr == c].var(0, ddof=1)), 1) for c in range(1, C + 1)])
c3 = L.argmax(1) + 1
I = knn_szomszedok(Ztr, Zte, 5); c4 = knn_osztaly(I, ytr, 5, C)
T = fa_osztaly_epit(Ztr, ytr, C, 5, 5); c5 = fa_becsul(T, Zte)
for nv, cc in zip(["logisztikus (OvR)", "LDA", "naiv Bayes", "kNN (k = 5)", "fa (mélység 5)"], [c1, c2, c3, c4, c5]):
    print(f"{nv:18s} pontosság: {np.mean(cc == yte):.3f}")
K = np.zeros((C, C), int); np.add.at(K, (yte - 1, c2 - 1), 1)
print("az LDA keveredési mátrixa (sor: valódi, oszlop: becsült):")
for c in range(C): print(f"  {nev[c]:12s} " + "".join(f"{v:4d}" for v in K[c]))

# %% [markdown]
# ## 6.3. példa – PCA-maradékok mint jellemzők

# %%
Zn = Ztr[ytr == 1]; Pp = np.linalg.svd(Zn - Zn.mean(0), full_matrices=False)[2][:4].T
Etr, Ete = Ztr - Ztr @ Pp @ Pp.T, Zte - Zte @ Pp @ Pp.T
Ftr, Fte = np.c_[Ztr @ Pp, Etr], np.c_[Zte @ Pp, Ete]
d4 = knn_osztaly(knn_szomszedok(Etr, Ete, 5), ytr, 5, C); d5 = fa_becsul(fa_osztaly_epit(Ftr, ytr, C, 5, 5), Fte)
print(f"kNN (k = 5) a maradékokon: {np.mean(d4 == yte):.3f}; fa (mélység 5) score-okon és maradékokon: {np.mean(d5 == yte):.3f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
yv = np.array([1] * 8 + [0] * 5, bool); yp = np.array([0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 1], bool)
TP, FP, FN, TN = np.sum(yp & yv), np.sum(yp & ~yv), np.sum(~yp & yv), np.sum(~yp & ~yv)
print(f"6.1: TP {TP} FP {FP} FN {FN} TN {TN}; pontosság {(TP+TN)/13:.3f}, precizitás {TP/(TP+FP):.3f}, felidézés {TP/(TP+FN):.3f}, F1 {2*TP/(2*TP+FP+FN):.3f}, specificitás {TN/(TN+FP):.3f}")
H = lambda a, b: -(a / (a + b)) * np.log2(a / (a + b)) - (b / (a + b)) * np.log2(b / (a + b))
print(f"6.2: H(S) = {H(29,35):.4f}; A1: H = {H(21,5):.4f}, {H(8,30):.4f}, nyereség {H(29,35)-26/64*H(21,5)-38/64*H(8,30):.4f}; "
      f"A2: H = {H(18,33):.4f}, {H(11,2):.4f}, nyereség {H(29,35)-51/64*H(18,33)-13/64*H(11,2):.4f}")
gini = lambda a, b: 1 - (a / (a + b)) ** 2 - (b / (a + b)) ** 2
print(f"     Gini: S {gini(29,35):.4f}; A1 csökkenés {gini(29,35)-26/64*gini(21,5)-38/64*gini(8,30):.4f}; A2 csökkenés {gini(29,35)-51/64*gini(18,33)-13/64*gini(11,2):.4f}")
print(f"6.3: P(hibás | Gép2) = {0.5*0.01/0.4:.4f}; naiv Bayes: P(gyalog | X) = {(3/10)*(10/30)/(4/30):.4f}")
e = 1 / 8; a = 0.5 * np.log((1 - e) / e); w = [7 * e * np.exp(-a), e * np.exp(a)]
print(f"6.4: amount of say = {a:.4f}; új súlyok: helyes {e*np.exp(-a):.4f}, hibás {e*np.exp(a):.4f}; normálva: {e*np.exp(-a)/sum(w):.4f}, {e*np.exp(a)/sum(w):.4f}")
o = np.argsort(-p, kind="stable"); ps, ys = p[o], yb[o]; tp = np.cumsum(ys); j = int(np.argmax(tp / yb.sum() >= 0.99)) + 1
print(f"6.5: küszöb a 99 %-os felidézéshez: p >= {ps[j-1]:.3f}; ekkor precizitás {tp[j-1]/j:.3f}, FP = {int(j - tp[j-1])}")
