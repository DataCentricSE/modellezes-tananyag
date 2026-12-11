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
# # 19. fejezet – Háromfázisú (gáz–folyadék–szilárd) reaktorok
#
# *A könyvben közölt MATLAB-kód (`matlab/ch19/fejezet19_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

p = dict(H=0.03, cG0=37.0, cA0=50.0, uG=0.02, uL=0.002, LR=3.0, bLaL=0.05, bSaS=0.2,
         epsS=0.6, k=0.05, K=0.01, R=1.5e-3, De=1e-9)
eta_gomb = lambda phi: 3 / phi**2 * (phi / np.tanh(phi) - 1)

def helyi_sebesseg(cLO, cA, p):
    kv = p["k"] * cA / (1 + p["K"] * cA); phi = max(p["R"] * np.sqrt(kv / p["De"]), 1e-6)
    eta = eta_gomb(phi); kr = p["epsS"] * eta * kv
    cOS = p["bSaS"] * cLO / (p["bSaS"] + kr)
    return kr * cOS, eta, kv, kr

def csorgedezo_agy(z, y, p):
    cGO, cLO, cLA = y[0], y[1], max(y[2], 0.0)
    NGL = p["bLaL"] * (p["H"] * cGO - cLO); J = helyi_sebesseg(cLO, cLA, p)[0]
    return [-NGL / p["uG"], (NGL - J) / p["uL"], -J / p["uL"]]

# %% [markdown]
# ## 19.1. példa – LHHW-sebesség

# %%
cA = np.array([1, 10, 100, 1000])
for K in [0.001, 0.01, 0.1]:
    r = p["k"] * cA / (1 + K * cA)
    print(f"K = {K:5.3f} m3/mol: r = " + " ".join(f"{x:7.3f}" for x in r) + f"  mol/(m3 s);  r_max = k/K = {p['k']/K:.1f}")
cs = np.logspace(-1, 4, 200)
for K in [0.001, 0.01, 0.1]: plt.loglog(cs, p["k"] * cs / (1 + K * cs), label=f"K = {K}")
plt.ylim(1e-3, 100); plt.xlabel("c_A [mol/m3]"); plt.ylabel("r/c_O2 [1/s]"); plt.legend(); plt.show()

# %% [markdown]
# ## 19.2. példa – soros ellenállások

# %%
cstar = p["H"] * p["cG0"]
J0, eta0, kv, kr = helyi_sebesseg(cstar, p["cA0"], p)
print(f"c* = {cstar:.2f} mol/m3, kv = {kv:.3f} 1/s, Thiele = {p['R']*np.sqrt(kv/p['De']):.1f}, eta = {eta0:.4f}")
Rt = np.array([1 / p["bLaL"], 1 / p["bSaS"], 1 / kr]); a = 100 * Rt / Rt.sum()
print(f"ellenállások [s]: gáz-foly. {Rt[0]:.1f}, foly.-szil. {Rt[1]:.1f}, szemcse {Rt[2]:.1f}  ({a[0]:.0f} / {a[1]:.0f} / {a[2]:.0f} %)")
print(f"eredő sebesség: {cstar/Rt.sum():.4f} mol/(m3 s)")

# %% [markdown]
# ## 19.3. példa – csörgedező ágy

# %%
def megold(p, L, n=301):
    zz = np.linspace(0, L, n)
    s = solve_ivp(csorgedezo_agy, [0, L], [p["cG0"], 0, p["cA0"]], t_eval=zz, args=(p,), rtol=1e-8, atol=1e-10)
    return s.t, s.y
z, Y = megold(p, p["LR"]); XA = 1 - Y[2, -1] / p["cA0"]
print(f"kilépés: cGO = {Y[0,-1]:.2f} mol/m3 ({100*(1-Y[0,-1]/p['cG0']):.1f} % O2 fogyott), cLO = {Y[1,-1]:.3f} mol/m3")
print(f"         cLA = {Y[2,-1]:.2f} mol/m3, X_A = {XA:.3f}")
print(f"a kilépő folyadék O2-telítettsége: c_LO/c* = {100*Y[1,-1]/(p['H']*Y[0,-1]):.0f} %")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(z, Y[1], "b", z, p["H"] * Y[0], "r--"); ax[0].legend(["folyadék", "c* = H c_G"]); ax[0].set_xlabel("z [m]")
ax[1].plot(z, Y[2], "k"); ax[1].set_xlabel("z [m]"); ax[1].set_ylabel("c_A [mol/m3]"); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
for R in [0.5e-3, 1.5e-3, 3e-3]:
    phi = R * np.sqrt(kv / p["De"]); print(f"19.1: R = {R*1e3:.1f} mm: Thiele = {phi:.1f}, eta = {eta_gomb(phi):.4f} (3/Thiele {3/phi:.4f})")
print(f"19.2: cA = 1/K = {1/p['K']:.0f} mol/m3")
print(f"19.3: R = 0,5 mm: X_A = {1 - megold(dict(p, R=0.5e-3), p['LR'])[1][2, -1]/p['cA0']:.3f}")
print(f"19.4: kétszeres bLaL: X_A = {1 - megold(dict(p, bLaL=0.1), p['LR'])[1][2, -1]/p['cA0']:.3f}")
z5, Y5 = megold(p, 20.0, 2001); X5 = 1 - Y5[2] / p["cA0"]; i = np.argmax(X5 >= 0.9)
print(f"19.5: L(90 %) = {z5[i-1] + (0.9 - X5[i-1])/(X5[i] - X5[i-1])*(z5[i] - z5[i-1]):.2f} m")
