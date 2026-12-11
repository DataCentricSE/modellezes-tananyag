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
# # 18. fejezet – Gáz–szilárd reaktorok
#
# *A könyvben közölt MATLAB-kód (`matlab/ch18/fejezet18_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from math import factorial
from scipy.integrate import quad
from scipy.optimize import brentq
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def konverzio_szemcse(t, tau, rezsim):
    th = np.minimum(np.asarray(t, float) / tau, 1.0)
    if rezsim == "film":
        return th
    if rezsim == "reakcio":
        return 1 - (1 - th)**3
    lo, hi = np.zeros_like(th), np.ones_like(th)       # hamu: 1 - 3y^2 + 2y^3 = th, y = (1-X)^(1/3)
    for _ in range(60):
        y = (lo + hi) / 2; g = 1 - 3 * y**2 + 2 * y**3 - th
        lo = np.where(g > 0, y, lo); hi = np.where(g <= 0, y, hi)
    return 1 - ((lo + hi) / 2)**3

def reaktor_konverzio(tatl, tau, phi, rezsim, N):
    tau, phi = np.atleast_1d(tau).astype(float), np.atleast_1d(phi).astype(float)
    if np.isinf(N):
        return float(np.sum(phi * konverzio_szemcse(tatl, tau, rezsim)))
    E = lambda t: t**(N - 1) / (factorial(N - 1) * (tatl / N)**N) * np.exp(-N * t / tatl)
    return 1 - sum(p * quad(lambda t: (1 - konverzio_szemcse(t, T, rezsim)) * E(t), 0, T,
                            epsabs=1e-12, epsrel=1e-10, limit=200)[0] for p, T in zip(phi, tau))

# %% [markdown]
# ## 18.1. példa – szénszemcse kiégése

# %%
rhoB = 2000 / 0.012; Rg, p, yO2 = 8.314, 101325.0, 0.21
kfel = lambda T: 1e5 * np.exp(-18000 / T); Dg = lambda T: 2e-5 * (T / 300)**1.75
Rl = np.array([10, 50, 200, 1000]) * 1e-6
for T in [1200, 1800]:
    cA = yO2 * p / (Rg * T); tf = rhoB * Rl**2 / (2 * Dg(T) * cA); tr = rhoB * Rl / (kfel(T) * cA)
    print(f"T = {T} K: cA = {cA:.2f} mol/m3, k = {kfel(T):.3g} m/s, D = {Dg(T):.2e} m2/s")
    for R, a, b in zip(Rl, tf, tr):
        print(f"   R = {R*1e6:4.0f} µm: tau = {a+b:8.3f} s  (film {100*a/(a+b):5.1f} %, reakció {100*b/(a+b):5.1f} %)")
Rs = np.logspace(-6, -2.5, 200)
for T in [1200, 1800]:
    cA = yO2 * p / (Rg * T); plt.loglog(Rs * 1e6, rhoB / cA * (Rs**2 / (2 * Dg(T)) + Rs / kfel(T)), label=f"T = {T} K")
plt.xlabel("R [µm]"); plt.ylabel("τ [s]"); plt.legend(); plt.show()

# %% [markdown]
# ## 18.2. példa – szemcsehalmaz konverziója

# %%
phi, tau, tatl = [0.3, 0.4, 0.3], [5, 10, 20], 8
print(f"dugattyús: X = {reaktor_konverzio(tatl, tau, phi, 'reakcio', np.inf):.3f};  TKE: X = {reaktor_konverzio(tatl, tau, phi, 'reakcio', 1):.3f}")
for N in [2, 5, 20]:
    print(f"   {N:2d} tagú kaszkád: X = {reaktor_konverzio(tatl, tau, phi, 'reakcio', N):.3f}")

# %% [markdown]
# ## 18.3. példa – a meghatározó lépés hatása

# %%
rez = ["film", "hamu", "reakcio"]
print("egyforma szemcsék, tatl/tau:      0.5     1.0     2.0     5.0")
for r in rez:
    Xd = [reaktor_konverzio(x, 1, 1, r, np.inf) for x in [0.5, 1, 2, 5]]
    Xt = [reaktor_konverzio(x, 1, 1, r, 1) for x in [0.5, 1, 2, 5]]
    print(f"{r:8s} dugattyús 1-X:          " + "  ".join(f"{1-x:.4f}" for x in Xd))
    print(f"{r:8s} TKE       1-X:          " + "  ".join(f"{1-x:.4f}" for x in Xt))
rr = np.logspace(-1, 2, 40)
for r in rez:
    plt.loglog(rr, [1 - reaktor_konverzio(x, 1, 1, r, 1) for x in rr], label=r)
plt.xlabel("t_átl/τ"); plt.ylabel("1 - X"); plt.legend(); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
T = 1200; cA = yO2 * p / (Rg * T); R = 100e-6
print(f"18.1: tau_f = {rhoB*R**2/(2*Dg(T)*cA):.3f} s, tau_r = {rhoB*R/(kfel(T)*cA):.3f} s, R* = {2*Dg(T)/kfel(T)*1e6:.0f} µm")
print(f"18.2: TKE 99 %: {brentq(lambda x: reaktor_konverzio(x, tau, phi, 'reakcio', 1) - 0.99, 10, 5000):.0f} min")
for r, a in zip(rez, [1/2, 1/5, 1/4]):
    print(f"18.3: {r:8s} pontos {1-reaktor_konverzio(5, 1, 1, r, 1):.4f}, közelítés {a/5:.4f}")
print(f"18.4: TKE 95 %: {brentq(lambda x: reaktor_konverzio(x, tau, phi, 'reakcio', 1) - 0.95, 5, 500):.1f} min")
print("18.5: arány = 1.50")
