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
# # II. kötet, 8. fejezet – Neurális hálózatok
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch08/fejezet08_peldak.m`) Python-változata.* A háló (egy rejtett réteg,
# tanh, lineáris kimenet), a hiba-visszaterjesztés és az Adam-optimalizáló saját, a MATLAB-kóddal azonos kód;
# a determinisztikus kezdősúlyok miatt az eredmények a kerekítési hibán belül egyeznek. Keretrendszerrel:
# `sklearn.neural_network.MLPRegressor`, PyTorch, Keras.

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"
rmse_ = lambda y, yh: np.sqrt(np.mean((y - yh) ** 2))

def pm_egyenletes(n, s):
    u = np.empty(n)
    for i in range(n): s = (16807 * s) % 2147483647; u[i] = s / 2147483647
    return u, s

def pm_normal(n, s):
    m = (n + 1) // 2; u, s = pm_egyenletes(2 * m, s); u1, u2 = u[0::2], u[1::2]; r = np.sqrt(-2 * np.log(u1))
    z = np.empty(2 * m); z[0::2] = r * np.cos(2 * np.pi * u2); z[1::2] = r * np.sin(2 * np.pi * u2)
    return z[:n], s


def mlp_init(nin, nh, s):
    z, s = pm_normal(nh * nin + nh, s)
    return {"W1": z[:nh * nin].reshape(nin, nh).T / np.sqrt(nin), "b1": np.zeros(nh), "W2": z[nh * nin:] / np.sqrt(nh), "b2": 0.0}, s

def mlp_elore(P, X):
    H = np.tanh(X @ P["W1"].T + P["b1"]); return H @ P["W2"] + P["b2"], H

def mlp_tanit(P, X, y, Xv, yv, epoch, eta, lam=0.0):
    P = {k: np.copy(v) for k, v in P.items()}; n = len(X); b1, b2, ep = 0.9, 0.999, 1e-8
    M = {k: 0 * np.asarray(v, float) for k, v in P.items()}; V = {k: 0 * np.asarray(v, float) for k, v in P.items()}
    Jt, Jv = np.zeros(epoch), np.zeros(epoch); Jmin, Pbest, best = np.inf, P, 0
    for t in range(1, epoch + 1):
        yh, H = mlp_elore(P, X); e = yh - y
        G = {"W2": e @ H / n + lam * P["W2"] / n, "b2": e.mean()}
        dH = np.outer(e, P["W2"]) * (1 - H ** 2)
        G["W1"] = dH.T @ X / n + lam * P["W1"] / n; G["b1"] = dH.mean(0)
        for k in ("W1", "b1", "W2", "b2"):
            M[k] = b1 * M[k] + (1 - b1) * G[k]; V[k] = b2 * V[k] + (1 - b2) * G[k] ** 2
            P[k] = P[k] - eta * (M[k] / (1 - b1 ** t)) / (np.sqrt(V[k] / (1 - b2 ** t)) + ep)
        Jt[t - 1] = rmse_(mlp_elore(P, X)[0], y)
        if Xv is not None:
            Jv[t - 1] = rmse_(mlp_elore(P, Xv)[0], yv)
            if Jv[t - 1] < Jmin: Jmin, Pbest, best = Jv[t - 1], {k: np.copy(v) for k, v in P.items()}, t
    if Xv is not None: P = Pbest
    else: best = epoch
    return P, Jt, Jv, best

# %% [markdown]
# ## 8.1. példa – előreterjesztés kézzel

# %%
f = lambda x: np.exp(x) / (1 + np.exp(x))
x = np.array([1, -1, 2.]); W1 = np.array([[0.5, -0.1, -0.2], [0.6, 0.1, 0.7]]); w2 = np.array([0.1, -0.2])
I1 = x @ W1.T; O1 = f(I1); I2 = O1 @ w2; O2 = f(I2)
print(f"rejtett réteg: I1 = [{I1[0]:.3f} {I1[1]:.3f}], O1 = [{O1[0]:.3f} {O1[1]:.3f}]")
print(f"kimenet: I2 = {I2:.4f}, y = {O2:.4f}; hiba (2 - y)^2 = {(2 - O2)**2:.4f}")

# %% [markdown]
# ## 8.2. példa – CCPP neurális hálóval

# %%
C = pd.read_csv(adat + "ccpp.csv").to_numpy(); X, y = C[:, :4], C[:, 4]; n = len(y)
te = np.arange(1, n + 1) % 4 == 0; tr = ~te; itr = np.flatnonzero(tr); kk = np.arange(1, len(itr) + 1)
va, ta = itr[kk % 5 == 0], itr[kk % 5 != 0]
mx, sx, my, sy = X[ta].mean(0), X[ta].std(0, ddof=1), y[ta].mean(), y[ta].std(ddof=1)
Z = (X - mx) / sx; yz = (y - my) / sy
s = 42; P0, s = mlp_init(4, 10, s)
P, Jt, Jv, best = mlp_tanit(P0, Z[ta], yz[ta], Z[va], yz[va], 5000, 0.03)
yh = my + sy * mlp_elore(P, Z)[0]
print(f"4-10-1 háló, {10*4+10+10+1} paraméter; legjobb validációs epoch: {best}")
print(f"RMSE [MW]: tanító {rmse_(y[ta], yh[ta]):.3f}, validációs {rmse_(y[va], yh[va]):.3f}, teszt {rmse_(y[te], yh[te]):.3f} (lineáris regresszió: 4.542)")
plt.semilogy(sy * Jt); plt.semilogy(sy * Jv, "--"); plt.ylim(3, 30); plt.show()

# %% [markdown]
# ## 8.3. példa – túltanulás és korai leállítás

# %%
kis = ta[:60]; P0, s = mlp_init(4, 30, s)
Pk, Jtk, Jvk, bk = mlp_tanit(P0, Z[kis], yz[kis], Z[va], yz[va], 3000, 0.01)
Pv = mlp_tanit(P0, Z[kis], yz[kis], None, None, 3000, 0.01, 0)[0]
Pr = mlp_tanit(P0, Z[kis], yz[kis], None, None, 3000, 0.01, 5)[0]
r = lambda P: (rmse_(y[kis], my + sy * mlp_elore(P, Z[kis])[0]), rmse_(y[te], my + sy * mlp_elore(P, Z[te])[0]))
print("4-30-1 háló (181 paraméter), 60 tanítóminta; RMSE [MW] (tanító / teszt):")
print("  3000 epoch végén:            {:.3f} / {:.3f}".format(*r(Pv)))
print(f"  korai leállítás (epoch {bk:4d}): " + "{:.3f} / {:.3f}".format(*r(Pk)))
print("  L2-regularizáció (lambda = 5): {:.3f} / {:.3f}".format(*r(Pr)))

# %% [markdown]
# ## 8.4. példa – dinamikus neurális soft sensor

# %%
B = pd.read_csv(adat + "debutanizer.csv").to_numpy(); U, yb = B[:, :7], B[:, 7]; nb = len(yb)
kesl = [0, 5, 10, 15, 20]; F = np.hstack([U[20 - l:nb - l] for l in kesl]); yy = yb[20:]; h = len(yy) // 2; hv = int(np.floor(0.8 * h))
mf, sf = F[:hv].mean(0), F[:hv].std(0, ddof=1); Fz = (F - mf) / sf; m0, s0 = yy[:hv].mean(), yy[:hv].std(ddof=1)
P0, s = mlp_init(35, 10, s)
Pd, _, _, bd = mlp_tanit(P0, Fz[:hv], (yy[:hv] - m0) / s0, Fz[hv:h], (yy[hv:h] - m0) / s0, 2000, 0.003, 50)
yd = m0 + s0 * mlp_elore(Pd, Fz)[0]
print(f"35-10-1 háló (371 paraméter), legjobb epoch {bd}: tanító RMSE {rmse_(yy[:hv], yd[:hv]):.4f}, teszt RMSE {rmse_(yy[h:], yd[h:]):.4f} (lineáris: 0.1277, PLS: 0.1247)")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
g = lambda x: 1 / (1 + np.exp(-x))
xi = np.array([-1, 2, 1, 0.5]); Wa = np.array([[0.4, 0.1, 0.3, -0.2], [0.2, -0.5, 0.6, 0.3]]); Wb = np.array([[0.5, 0.3], [-0.1, 0.2]]); wc = np.array([0.2, 0.25])
h1 = g(xi @ Wa.T); h2 = g(h1 @ Wb.T); yo = g(h2 @ wc)
print(f"8.1: h1 = [{h1[0]:.4f} {h1[1]:.4f}], h2 = [{h2[0]:.4f} {h2[1]:.4f}], y = {yo:.4f}, hiba (0.5 - y)^2 = {(0.5-yo)**2:.6f}")
print(f"8.2: paraméterek: 4-10-1: {4*10+10+10+1}, 35-10-1: {35*10+10+10+1}, 400-25-10: {400*25+25+25*10+10}, 4-30-30-1: {4*30+30+30*30+30+30+1}")
E = lambda w: (2 - f(f(x @ W1.T) @ w)) ** 2; O1 = f(x @ W1.T); yo1 = f(O1 @ w2)
ga = -2 * (2 - yo1) * yo1 * (1 - yo1) * O1; d = 1e-6
gn = [(E(w2 + [d, 0]) - E(w2 - [d, 0])) / (2 * d), (E(w2 + [0, d]) - E(w2 - [0, d])) / (2 * d)]
print(f"8.3: dE/dw2 analitikusan [{ga[0]:.5f} {ga[1]:.5f}], numerikusan [{gn[0]:.5f} {gn[1]:.5f}]; egy lépés (eta = 0.5) után y = {f(O1 @ (w2 - 0.5*ga)):.4f}")
xs = np.array([-1, 0, 2.])
print("8.4: x = -1, 0, 2: lépcső " + "".join(f"{v:g} " for v in (xs >= 0).astype(float)) + "; tanh " + "".join(f"{v:.4f} " for v in np.tanh(xs))
      + "; szigmoid " + "".join(f"{v:.4f} " for v in g(xs)) + "; ReLU " + "".join(f"{v:g} " for v in np.maximum(0, xs)))
out = "8.5: rejtett neuronok száma (1500 epoch): "
for nh in [2, 5, 20]:
    Q0, s = mlp_init(4, nh, s); Q = mlp_tanit(Q0, Z[ta], yz[ta], Z[va], yz[va], 1500, 0.01)[0]
    out += f"{nh}: teszt RMSE {rmse_(y[te], my + sy * mlp_elore(Q, Z[te])[0]):.3f}; "
print(out)
