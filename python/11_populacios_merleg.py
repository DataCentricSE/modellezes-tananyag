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
# # 11. fejezet – Szemcsehalmazok és a populációs mérleg
#
# *A könyvben közölt MATLAB-kód (`matlab/ch11/fejezet11_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
mom = lambda L, n, j: np.sum(L**j * n) * (L[1] - L[0])

def pbe_upwind(n, G, B0, dL, dt, tveg, tau=np.inf, nbe=0.0):
    C = G * dt / dL; assert C <= 1
    for k in range(round(tveg / dt)):
        nbal = np.r_[B0 / G, n[:-1]]
        n = n - C * (n - nbal) + dt * (nbe - n) / tau
    return n

# %% [markdown]
# ## 11.1. példa – szakaszos kristályosítás

# %%
L = np.arange(0.5, 400, 1.0); N0 = 1e4
n0 = N0 / (10 * np.sqrt(2 * np.pi)) * np.exp(-(L - 100) ** 2 / (2 * 10**2))
n = pbe_upwind(n0, 2, 500, 1, 0.25, 60)
m00, m10 = mom(L, n0, 0), mom(L, n0, 1)
print(f"mu0 = {mom(L, n, 0):.1f} ({m00 + 500 * 60:.1f}); mu1 = {mom(L, n, 1):.4g} ({m10 + 2 * (m00 * 60 + 500 * 60**2 / 2):.4g})")
k = L > 150; print(f"beoltókristályok átlaga: {mom(L[k], n[k], 1) / mom(L[k], n[k], 0):.2f} µm")
plt.plot(L, n0, "k--", L, n); plt.xlim(0, 300); plt.show()

# %% [markdown]
# ## 11.2. példa – MSMPR

# %%
L2 = np.arange(0.5, 600, 1.0); n2 = pbe_upwind(np.zeros_like(L2), 2, 500, 1, 0.25, 300, tau=30)
nan_ = 250 * np.exp(-L2 / 60); m3 = L2**3 * n2
print(f"n(0) {n2[0]:.2f} vs {nan_[0]:.2f}; mu0 {mom(L2, n2, 0):.0f}; L_D {L2[np.argmax(m3)]:.1f}; átlag {mom(L2, n2, 1) / mom(L2, n2, 0):.2f}")

# %% [markdown]
# ## 11.3. példa – Smoluchowski-egyenlet

# %%
K, beta = 300, 1.0
def smol(t, n):
    kepz = np.convolve(n, n)
    return beta / 2 * np.r_[0, kepz[:K - 1]] - beta * n * n.sum()
s = solve_ivp(smol, (0, 10), np.r_[1, np.zeros(K - 1)], t_eval=[2, 5, 10], rtol=1e-9, atol=1e-12)
kk = np.arange(1, K + 1)
for i, t in enumerate(s.t):
    T = beta * t / 2; an = (T / (1 + T)) ** (kk - 1) / (1 + T) ** 2
    print(f"t = {t:4.1f}: N = {s.y[:, i].sum():.5f} ({1 / (1 + T):.5f}), tömeg {kk @ s.y[:, i]:.6f}, max. hiba {np.abs(s.y[:, i] - an).max():.1e}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
n00, Lt = 250, 60
print(f"11.1: mu0 {n00 * Lt}, mu1 {n00 * Lt**2:.4g}, mu3 {6 * n00 * Lt**4:.4g}")
for dL in (1, 5):
    Lx = np.arange(dL / 2, 400, dL); nx0 = N0 / (10 * np.sqrt(2 * np.pi)) * np.exp(-(Lx - 100) ** 2 / 200)
    for C in (0.5, 1):
        nx = pbe_upwind(nx0, 2, 0, dL, C * dL / 2, 60)
        m0 = mom(Lx, nx, 0); m1 = mom(Lx, nx, 1) / m0
        print(f"11.2: dL = {dL}, C = {C}: átlag {m1:.2f}, szórás {np.sqrt(mom(Lx, nx, 2) / m0 - m1**2):.2f}")
mk = 0.52 * 2.66e-12 * 6 * n00 * Lt**4
print(f"11.3: t1/2 = 2;  11.4: {mk:.4f} g/L, B0 = {500 * 10 / mk:.3g};  11.5: {np.log(2) / 0.05:.1f} min")
