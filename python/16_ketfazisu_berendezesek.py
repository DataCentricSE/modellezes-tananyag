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
# # 16. fejezet – Gáz–folyadék berendezések modellezése és tervezése
#
# *A könyvben közölt MATLAB-kód (`matlab/ch16/fejezet16_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

# %% [markdown]
# ## 16.1. példa – fajlagos határfelület buborékméret-eloszlásból

# %%
dm, sd, epsG = 3.0, 1.0, 0.15
Ed2, Ed3 = dm**2 + sd**2, dm**3 + 3 * dm * sd**2
Fe, Ve = np.pi * Ed2, np.pi / 6 * Ed3
n = epsG / (Ve * 1e-9); omega = n * Fe * 1e-6; d32 = Ed3 / Ed2
print(f"<Fe> = {Fe:.2f} mm2, <Ve> = {Ve:.2f} mm3, n = {n:.4g} db/m3")
print(f"omega = n<Fe> = {omega:.1f} m2/m3;  d32 = {d32:.2f} mm")
print(f"6 epsG/d32 = {6*epsG/(d32*1e-3):.1f} m2/m3;  6 epsG/<d> = {6*epsG/(dm*1e-3):.1f} m2/m3")
rng = np.random.default_rng(1); d = dm + sd * rng.standard_normal(1_000_000); d = d[d > 0]
print(f"Monte-Carlo: omega = {6*epsG*np.mean(d**2)/np.mean(d**3)*1e3:.1f} m2/m3")

# %% [markdown]
# ## 16.2. példa – anyagmérleg és naiv becslés (egységek: kmol, m3, h, bar)

# %%
termeles, nu, L, G, pt = 27.5, 1.5, 24.4, 245.0, 13.6
pAbe, H, k, D, rho, mu = 0.21 * pt, 126.6, 2400.0, 5.2e-6, 750.0, 0.828
betaL = 4.14e-4 * 3600
NA = nu * termeles
pAki = lambda cA: pAbe - (NA + L * cA) * pt / G
cs = brentq(lambda c: c - pAki(c) / H, 1e-6, 1e-2)
print(f"O2-igény {NA:.2f} kmol/h, kilépő pA = {pAki(cs):.3f} bar, c* = {cs*1e3:.2f} mol/m3")
print(f"naiv folyadéktérfogat: VF = {termeles/(k*cs):.2f} m3")
print(f"Ha = {np.sqrt(k/3600*D/3600)/(betaL/3600):.3f}")

# %% [markdown]
# ## 16.3. példa – kevert reaktor tervezése

# %%
def kevert(k, epsG=0.336, omega=2089.0, bL=betaL):
    bw = bL * omega
    F = lambda cA: bw * termeles / (k * cA * (1 - epsG)) * (pAki(cA) / H - cA) - (NA + L * cA)
    cA = brentq(F, 1e-4, cs * 0.999); V = termeles / (k * cA * (1 - epsG))
    return cA, V
cA, V = kevert(k); epsG = 0.336
print(f"cA = {cA*1e3:.2f} mol/m3 (c* = {pAki(cA)/H*1e3:.2f}), pA,ki = {pAki(cA):.3f} bar")
print(f"V = {V:.2f} m3 (VF = {V*(1-epsG):.2f}, VG = {V*epsG:.2f}), dR = HR = {(4*V/np.pi)**(1/3):.2f} m")

# %% [markdown]
# ## 16.4. példa – buborékoszlop

# %%
nuL = mu / rho; Sc = nuL / D
betaLb = 0.31 * (9.81 * 3600**2 * nuL)**(1/3) * Sc**(-2/3)
print(f"Sc = {Sc:.1f}, betaL = {betaLb/3600:.3e} m/s, Ha = {np.sqrt(k*D)/betaLb:.3f}")
def oszlop(bL, dR=2.0, epsG=0.137, omega=782.0):
    Q = np.pi * dR**2 / 4; bw = bL * omega
    Zg = lambda c: G * H / (bw * Q * pt) * np.log((pAbe - H * c) / (pAki(c) - H * c))
    Zf = lambda c: termeles / (k * c * Q * (1 - epsG))
    c = brentq(lambda c: Zg(c) - Zf(c), 1e-4, pAki(cs) / H * 0.999)
    return c, Zf(c), Q * Zf(c), Q, bw
cA, Z, V, Q, bw = oszlop(betaLb)
print(f"cA = {cA*1e3:.2f} mol/m3, pA,ki = {pAki(cA):.3f} bar, Z = {Z:.2f} m, V = {V:.2f} m3 (VF = {V*(1-0.137):.2f} m3)")
zz = np.linspace(0, Z, 200); pz = H * cA + (pAbe - H * cA) * np.exp(-bw * Q * pt / (G * H) * zz)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(zz, pz); ax[0].set_xlabel("z [m]"); ax[0].set_ylabel("p_O2 [bar]")
ax[1].plot(zz, (pz / H - cA) * 1e3, "r"); ax[1].set_xlabel("z [m]"); ax[1].set_ylabel("c* - c_A [mol/m3]")
plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print(f"16.1: {6*0.2/2e-3:.0f} m2/m3, {6*0.15/3e-3:.0f} m2/m3")
G2 = NA * 1.5 / 0.21; print(f"16.2: G = {G2:.1f} kmol/h, pA,ki = {pAbe - NA*pt/G2:.3f} bar")
m = H / (0.08314 * 433); RL, RG = 1 / (betaL / 3600), 1 / (m * 0.01)
print(f"16.3: m = {m:.2f}, folyadékoldali arány {100*RL/(RL+RG):.2f} %")
c2, V2 = kevert(2 * k); print(f"16.4: cA = {c2*1e3:.2f} mol/m3, V = {V2:.2f} m3 (naiv {termeles/(2*k*cs)/(1-0.336):.2f} m3)")
for bL in [betaLb, betaL]:
    c5, Z5, V5, *_ = oszlop(bL); print(f"16.5: betaL = {bL/3600:.3e} m/s: cA = {c5*1e3:.2f} mol/m3, Z = {Z5:.2f} m, V = {V5:.2f} m3")
