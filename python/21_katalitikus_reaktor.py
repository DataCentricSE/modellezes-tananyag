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
# # 21. fejezet – Katalitikus csőreaktor: metanolszintézis LHHW-kinetikával
#
# *A könyvben közölt MATLAB-kód (`matlab/ch21/fejezet21_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def metanol_sebesseg(p, T):
    p = np.maximum(p, 0); pCO, pCO2, pH2, pH2O, pM = p; pH2 = max(pH2, 1.0)
    ads = (1 + 3453.38 * pH2O / pH2 + 1.578e-3 * np.exp(2068.44 / T) * np.sqrt(pH2)
           + 6.62e-16 * np.exp(14928.915 / T) * pH2O)
    r1 = (1.07e-13 * np.exp(4413.76 / T) * pCO2 * pH2 - 4.182e7 * np.exp(-2645.966 / T) * pM * pH2O / pH2**2) / ads**3
    r2 = (122 * np.exp(-11398.24 / T) * pCO2 - 1.1412 * np.exp(-6624.98 / T) * pCO * pH2O / pH2) / ads
    return np.array([r1, r2])

NU = np.array([[0, 1], [-1, -1], [-3, -1], [1, 1], [1, 0]])
def metanol_futtat(F0, T, P, W, xi=None):
    f = lambda x, F: W * 3600 * NU @ metanol_sebesseg(P * F / F.sum(), T)
    s = solve_ivp(f, [0, 1], np.asarray(F0, float), method="BDF", t_eval=xi, rtol=1e-7, atol=1e-6)
    return s.t, s.y.T

nevek = ["CO", "CO2", "H2", "H2O", "CH3OH"]
F0 = 36500 * np.array([0.10, 0.08, 0.80, 0.004, 0.016])
Nt, L, D, rhop, epsb = 7900, 12.0, 0.04, 1775.0, 0.4
W = Nt * np.pi * D**2 / 4 * L * rhop * (1 - epsb)

# %% [markdown]
# ## 21.1. példa – Aspen-paraméterek

# %%
tagok = [("r1 hajtóerő, előre", 1.07e-13, 4413.76), ("r1 hajtóerő, vissza", 4.182e7, -2645.966),
         ("r2 hajtóerő, előre", 122, -11398.24), ("r2 hajtóerő, vissza", 1.1412, -6624.98),
         ("adszorpció, H2O/H2", 3453.38, 0), ("adszorpció, H2^0,5", 1.578e-3, 2068.44), ("adszorpció, H2O", 6.62e-16, 14928.915)]
for n, k0, B in tagok: print(f"{n:22s} {np.log(k0):12.4f} {B:10.2f}")
T = 523.15
print(f"250 °C: K1 = {1.07e-13*np.exp(4413.76/T)/(4.182e7*np.exp(-2645.966/T)):.3e} Pa^-2, K2 = {122*np.exp(-11398.24/T)/(1.1412*np.exp(-6624.98/T)):.4f}")

# %% [markdown]
# ## 21.2. példa – 250 °C, 150 bar

# %%
print(f"katalizátortömeg: W = {W:.0f} kg")
xi, F = metanol_futtat(F0, 523.15, 150e5, W, np.linspace(0, 1, 121)); Fe = F[-1]
for n, a, b in zip(nevek, F0, Fe): print(f"{n:6s} {a:10.0f} {b:10.0f}")
print(f"CO2-konverzió {1-Fe[1]/F0[1]:.3f}, (CO+CO2)-konverzió {1-(Fe[0]+Fe[1])/(F0[0]+F0[1]):.3f}, S = {Fe[4]/Fe[0]:.2f}")
y = F / F.sum(axis=1, keepdims=True)
plt.plot(xi * L, y[:, [0, 1, 3, 4]]); plt.legend([nevek[i] for i in [0, 1, 3, 4]]); plt.xlabel("z [m]"); plt.ylabel("móltört"); plt.show()

# %% [markdown]
# ## 21.3. példa – érzékenységvizsgálat

# %%
TC, PB = np.arange(200, 281, 10), np.arange(50, 151, 20)
S = np.array([[(lambda Fk: Fk[-1, 4] / Fk[-1, 0])(metanol_futtat(F0, t + 273.15, p * 1e5, W)[1]) for t in TC] for p in PB])
i, j = np.unravel_index(S.argmax(), S.shape)
print(f"a legnagyobb szelektivitás: S = {S.max():.2f} (T = {TC[j]} °C, P = {PB[i]} bar)")
print("T [°C]:      " + "".join(f"{t:6d}" for t in TC))
for p, row in zip(PB, S): print(f"P = {p:3d} bar: " + "".join(f"{v:6.2f}" for v in row))
for p, row in zip(PB, S): plt.plot(TC, row, "o-", label=f"{p} bar")
plt.xlabel("T [°C]"); plt.ylabel("S"); plt.legend(); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print(f"21.1: {np.log(3453.38):.4f}, {np.log(1.578e-3):.4f}, {np.log(6.62e-16):.4f}")
xi1, xi2 = Fe[4] - F0[4], Fe[0] - F0[0]
print(f"21.2: xi1 = {xi1:.0f}, xi2 = {xi2:.0f} kmol/h; Q = {-(xi1*-49.5e3 + xi2*41.2e3)/3600/1e3:.1f} MW")
K2 = lambda T: 122 * np.exp(-11398.24 / T) / (1.1412 * np.exp(-6624.98 / T)); print(f"21.3: {K2(493.15):.4f}, {K2(553.15):.4f}")
W2 = 8500 * np.pi * D**2 / 4 * 12.9 * rhop * (1 - epsb); Fk = metanol_futtat(39000 / 36500 * F0, 523.15, 150e5, W2)[1]
print(f"21.4: CH3OH = {Fk[-1,4]:.0f} kmol/h, S = {Fk[-1,4]/Fk[-1,0]:.2f}")
for co in [500, 1000, 2000, 3650]:
    Fc = F0.copy(); Fc[0] = co; Fk = metanol_futtat(Fc, 523.15, 150e5, W)[1]; print(f"21.5: CO = {co}: S = {Fk[-1,4]/Fk[-1,0]:.2f}")
