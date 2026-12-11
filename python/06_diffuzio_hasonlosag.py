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
# # 6. fejezet – Instacionárius diffúzió és reakció: közelítő megoldások, hasonlóság, analógia
#
# *A könyvben közölt MATLAB-kód (`matlab/ch06/fejezet06_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erfc

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def diffreak_explicit(p, L, N, dt, tveg, tment=()):
    dx = L / N; x = np.arange(N + 1) * dx
    nl = int(np.ceil(tveg / dt - 1e-9)); dt = tveg / nl; r = p["D"] * dt / dx**2
    c = np.zeros(N + 1); c[0] = p["c0"]; tk = np.arange(nl + 1) * dt; j = np.full(nl + 1, np.nan)
    prof = []; m = 0
    with np.errstate(over="ignore", invalid="ignore"):
        for n in range(nl):
            cj = np.r_[c[2:], c[-2]]
            c[1:] = c[1:] + r * (c[:-1] - 2 * c[1:] + cj) - dt * p["k"] * c[1:] ** 2
            j[n + 1] = -p["D"] * (-3 * c[0] + 4 * c[1] - c[2]) / (2 * dx)
            while m < len(tment) and abs(tk[n + 1] - tment[m]) < dt / 2:
                prof.append(c.copy()); m += 1
    return x, np.array(prof).T, tk, j

def diffreak_szemiimplicit(p, L, N, dt, tveg):
    dx = L / N; nl = int(np.ceil(tveg / dt - 1e-9)); dt = tveg / nl; r = p["D"] * dt / dx**2
    c = np.zeros(N + 1); c[0] = p["c0"]; a = dt * p["k"]
    for n in range(nl):
        for i in range(1, N + 1):
            jobb = c[i + 1] if i < N else c[N - 1]
            c[i] = (c[i] + r * (c[i - 1] + jobb) - a * c[i] ** 2) / (1 + 2 * r)
    return -p["D"] * (-3 * c[0] + 4 * c[1] - c[2]) / (2 * dx)

# %% [markdown]
# ## 6.1. példa – határesetek

# %%
p = dict(D=1.5e-9, k=100.0, c0=0.1)
ell = np.sqrt(6 * p["D"] / (p["k"] * p["c0"])); jst = np.sqrt(2 / 3 * p["D"] * p["k"] * p["c0"] ** 3)
jfiz = lambda t: p["c0"] * np.sqrt(p["D"] / (np.pi * t))
print(f"l = {ell:.3e} m; j_st = {jst:.4e}; reakció nélkül j(0,1 s) = {jfiz(0.1):.4e}, j(1 s) = {jfiz(1):.4e}; t* = {p['D'] * p['c0']**2 / (np.pi * jst**2):.4f} s")

# %% [markdown]
# ## 6.2. példa – explicit és szemiimplicit séma

# %%
L, N = 3e-4, 300; dx = L / N; dtkrit = dx**2 / (2 * p["D"] + p["k"] * p["c0"] * dx**2)
_, _, _, jE1 = diffreak_explicit(p, L, N, 0.4 * dtkrit, 1)
print(f"dt_krit = {dtkrit:.4e} s; explicit: j(1 s) = {jE1[-1]:.4e}")
for f in (1, 10, 50):
    jS = diffreak_szemiimplicit(p, L, N, f * 0.4 * dtkrit, 1)
    print(f"szemiimplicit, dt = {f:2d} x 0,4 dt_krit: j(1 s) = {jS:.4e} (eltérés {100 * (jS / jE1[-1] - 1):5.2f} %)")
_, _, _, jI = diffreak_explicit(p, L, N, 1.05 * dtkrit, 0.2)
print("explicit, 1,05 dt_krit: max |j| =", np.nanmax(np.abs(jI)))
N2 = 600; dx2 = L / N2; tment = [0.01, 0.03, 0.1, 0.3, 1]
x, cE, tk, jE = diffreak_explicit(p, L, N2, 0.4 * dx2**2 / (2 * p["D"] + p["k"] * p["c0"] * dx2**2), 1, tment)
print(f"explicit, dx = {dx2:.1e} m: j(1 s) = {jE[-1]:.4e}")

# %% [markdown]
# ## 6.3. példa – integrálmódszer

# %%
kc = p["k"] * p["c0"]
j_par = lambda t: 2 * p["D"] * p["c0"] / np.sqrt(10 * p["D"] / kc * (1 - np.exp(-6 * kc * t / 5)))
j_exp = lambda t: p["D"] * p["c0"] * np.sqrt(kc / (2 * p["D"]) / (1 - np.exp(-kc * t)))
for t in (0.02, 0.1, 1):
    jn = np.interp(t, tk[1:], jE[1:])
    print(f"t = {t:4.2f} s: num. {jn:.3e}; parab. {j_par(t):.3e} ({100 * (j_par(t) / jn - 1):+5.1f} %); exp. {j_exp(t):.3e} ({100 * (j_exp(t) / jn - 1):+5.1f} %)")
fig, ax = plt.subplots(1, 2, figsize=(11, 4)); tt = np.logspace(-3, 0, 200)
ax[0].loglog(tk[1:], jE[1:], tt, j_par(tt), "--", tt, j_exp(tt), "-.", tt, jfiz(tt), ":"); ax[0].axhline(jst, color="k", ls="--")
ax[0].legend(["numerikus", "parabolikus", "exponenciális", "reakció nélkül", "stacionárius"])
ax[1].plot(x * 1e6, cE); ax[1].set_xlim(0, 120); ax[1].set_xlabel("x [µm]")
plt.show()

# %% [markdown]
# ## 6.4. példa – hasonlóság

# %%
for s in (p, dict(D=6e-9, k=50.0, c0=0.4)):
    Lc = np.sqrt(s["D"] / (s["k"] * s["c0"])); tc = 1 / (s["k"] * s["c0"]); jc = s["D"] * s["c0"] / Lc
    dxs = 30 * Lc / 300; dts = 0.4 * dxs**2 / (2 * s["D"] + s["k"] * s["c0"] * dxs**2)
    xs, cs, tks, js = diffreak_explicit(s, 30 * Lc, 300, dts, 3 * tc, [0.3 * tc, 3 * tc])
    print(f"L_c = {Lc:.3e} m, t_c = {tc:.3f} s: j(t_c)/j_c = {np.interp(tc, tks[1:], js[1:]) / jc:.4f}, "
          f"j(3t_c)/j_c = {js[-1] / jc:.4f}, theta(1, 3) = {np.interp(1, xs / Lc, cs[:, 1]) / s['c0']:.4f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print(f"6.1: x10 = {ell * (np.sqrt(10) - 1):.3e} m")
k1 = np.argmax(np.abs(jE[1:] / jst - 1) < 0.01) + 1
print(f"6.2: integrálmódszer t95 = {5 / (6 * kc) * np.log(20):.4f} s; numerikus: {tk[k1]:.4f} s")
for f in (0.99, 1.01):
    print(f"6.3: dt = {f} dt_krit: j(1 s) = {diffreak_explicit(p, L, N, f * dtkrit, 1)[3][-1]:.4e}")
print("6.4: arányok", 0.5, round(1 / np.sqrt(2), 4), round(2**1.5, 4))
a, lam = 1.4e-7, 0.6
print(f"6.5: T = {20 + 60 * erfc(1e-3 / (2 * np.sqrt(a * 10))):.2f} °C, q = {lam * 60 / np.sqrt(np.pi * a * 10):.0f} W/m2, sqrt(a/D) = {np.sqrt(a / p['D']):.2f}")
