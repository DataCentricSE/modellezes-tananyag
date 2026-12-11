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
# # 8. fejezet – Mikrokeveredés
#
# *A könyvben közölt MATLAB-kód (`matlab/ch08/fejezet08_peldak.m`) Python-változata.*
# A Monte-Carlo eredmények a véletlenszám-generátor miatt a harmadik tizedesjegyben eltérhetnek a könyvtől.

# %%
import numpy as np
import matplotlib.pyplot as plt
from math import factorial
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq
from scipy.special import gammaln

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def kaszkad_E(t, N, tau):
    ti = tau / N
    return np.exp((N - 1) * np.log(np.maximum(t, 1e-300)) - gammaln(N) - N * np.log(ti) - t / ti)

def kaszkad_S(t, N, tau):          # 1 - F(t), kivonás nélkül
    x = N * t / tau
    return np.exp(-x) * sum(x**j / factorial(j) for j in range(N))

def max_kevert(r, E, S, cbe, L):
    Lam = lambda l: E(l) / S(l)
    cL = brentq(lambda c: -r(c) + Lam(L) * (c - cbe), 0, cbe)
    s = solve_ivp(lambda l, c: -r(c) + Lam(l) * (c - cbe), (L, 0), [cL], rtol=1e-10, atol=1e-12)
    return s.y[0, -1]

# %% [markdown]
# ## 8.1. példa – a sorrend hatása

# %%
k1 = k2 = 0.1
d1 = lambda c, t: c * np.exp(-k1 * t); t1 = lambda c, t: c / (1 + k1 * t)
d2 = lambda c, t: c / (1 + k2 * c * t); t2 = lambda c, t: (-1 + np.sqrt(1 + 4 * k2 * t * c)) / (2 * k2 * t)
for tau in (10, 30, 70):
    h = tau / 2
    print(f"tau = {tau}: 1. rend {t1(d1(1, h), h):.4f} {d1(t1(1, h), h):.4f}; 2. rend {t2(d2(1, h), h):.4f} {d2(t2(1, h), h):.4f}")

# %% [markdown]
# ## 8.2. példa – Zwietering határesetei

# %%
k, cbe, tau = 2.5, 1.0, 3.0
tt = np.linspace(0, 20 * tau, 60001)
for N in (1, 3):
    E = lambda t: kaszkad_E(t, N, tau); S = lambda t: kaszkad_S(t, N, tau)
    cseg = trapezoid(cbe / (1 + k * cbe * tt) * E(tt), tt)
    print(f"N = {N}: szegregált {cseg:.4f}, maximálisan kevert {max_kevert(lambda c: -k * c**2, E, S, cbe, 20 * tau):.4f}")

# %% [markdown]
# ## 8.3. példa – Curl-féle koaleszcencia–rediszperzió modell

# %%
def curl_modell(N=1000, dt=0.01, thmax=10, I=0, Da=5, cA0=1, cB0=1, kulon=True, rng=None):
    rng = rng or np.random.default_rng(2026)
    k = Da / cA0; c = np.zeros((N, 2)); ns = round(thmax / dt)
    th = np.arange(1, ns + 1) * dt; cA = np.empty(ns); tart = tarp = 0.0
    for s in range(ns):
        tart += N * dt; m = int(tart); tart -= m
        idx = rng.choice(N, m, replace=False)
        if kulon:
            felA = rng.random(m) < 0.5
            c[idx] = np.c_[cA0 * felA, cB0 * ~felA]
        else:
            c[idx] = [cA0 / 2, cB0 / 2]
        tarp += I * N * dt / 2; npar = min(int(tarp), N // 2); tarp -= npar
        if npar:
            q = rng.choice(N, 2 * npar, replace=False); i1, i2 = q[:npar], q[npar:]
            kozep = (c[i1] + c[i2]) / 2; c[i1] = kozep; c[i2] = kozep
        a, b = c[:, 0], c[:, 1]; d = a - b
        an = a / (1 + k * a * dt)
        j = np.abs(d) > 1e-12
        an[j] = d[j] * a[j] / (a[j] - b[j] * np.exp(-k * d[j] * dt))
        c = np.c_[an, an - d]; cA[s] = c[:, 0].mean()
    return th, cA

for I in (0, 2, 10, 50, 200):
    th, cA = curl_modell(I=I)
    print(f"I = {I:3d}: <cA> = {cA[th > 5].mean():.4f}")
    plt.plot(th, cA, lw=0.8, label=f"I = {I}")
cmikro = (-1 + np.sqrt(1 + 4 * 5 * 0.5)) / (2 * 5)
plt.axhline(cmikro, color="k", ls="--"); plt.legend(); plt.show()
print(f"mikrokevert TKE: {cmikro:.4f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
for n in (0.5, 1, 2): print(f"8.1: n = {n}: {(0.2**n + 0.8**n) / 2:.4f} vs {0.5**n:.4f}")
tt = np.linspace(0, 60, 60001)
E3 = lambda t: kaszkad_E(t, 3, 3); S3 = lambda t: kaszkad_S(t, 3, 3)
print(f"8.2: {trapezoid(np.exp(-tt) * E3(tt), tt):.4f} {max_kevert(lambda c: -c, E3, S3, 1, 60):.4f} {1 / 8:.4f}")
E1 = lambda t: np.exp(-t / 3) / 3; S1 = lambda t: np.exp(-t / 3)
print(f"8.3: szegregált {trapezoid(np.maximum(1 - 0.25 * tt, 0)**2 * E1(tt), tt):.4f}, max. kevert {max_kevert(lambda c: -0.5 * np.sqrt(max(c, 0)), E1, S1, 1, 60):.4f}")
for I in (0, 10):
    th, cA = curl_modell(I=I, kulon=False); print(f"8.4: előkevert, I = {I}: {cA[th > 5].mean():.4f}")
print(f"     elmélet: szegregált {trapezoid(0.5 / (1 + 2.5 * tt) * np.exp(-tt), tt):.4f}")
for Nn in (250, 1000, 4000):
    th, cA = curl_modell(N=Nn, I=10); print(f"8.5: N = {Nn}: {cA[th > 5].mean():.4f}, szórás {cA[th > 5].std(ddof=1):.4f}")
