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
# # 17. fejezet – Szilárd–folyadék reaktor: oldódás és reakció
#
# *A könyvben közölt MATLAB-kód (`matlab/ch17/fejezet17_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

p = dict(VF=1.0, rhoF=1000.0, mu=1e-3, cpF=4180.0, M=0.122, rhosz=1270.0, cpS=1200.0,
         D=1e-9, C=0.6, g=9.81, l0=1e-6, cs_ref=28.0, dHold=30e3, k_ref=1e-4, E=40e3,
         dHR=-60e3, Tref=298.15, R=8.314, UA=2000.0, VK=0.1, BH=1e-3, TH0=298.15, cB0=600.0)

def atadasi_tenyezo_szemcse(r, p):
    v = 2 * r**2 * p["g"] * (p["rhosz"] - p["rhoF"]) / (9 * p["mu"])
    Re = 2 * r * v * p["rhoF"] / p["mu"]; Sc = p["mu"] / (p["rhoF"] * p["D"])
    Sh = 2 + p["C"] * np.sqrt(Re) * Sc**(1/3)
    return Sh * p["D"] / (2 * r), Sh, Re, v

# %% [markdown]
# ## 17.1. példa – egy szemcse oldódása

# %%
cs = p["cs_ref"]
for r0 in np.array([50, 100, 200]) * 1e-6:
    b, Sh, Re, v = atadasi_tenyezo_szemcse(r0, p)
    te = quad(lambda r: p["rhosz"] / (atadasi_tenyezo_szemcse(r, p)[0] * p["M"] * cs), p["l0"], r0, epsrel=1e-10, limit=200)[0]
    tSh2 = p["rhosz"] * r0**2 / (2 * p["M"] * p["D"] * cs)
    print(f"r0 = {r0*1e6:3.0f} µm: v = {v*1e3:.2f} mm/s, Re = {Re:.3f}, Sh = {Sh:.2f} -> t = {te:5.0f} s (Sh = 2: {tSh2:5.0f} s)")

# %% [markdown]
# ## 17.2. példa – szakaszos reaktor méreteloszlással, reakcióval és hőmérleggel

# %%
def oldas_reaktor(t, y, p, N):
    n = len(N); r = y[:n]; cA, cB, T, TH = y[n], y[n + 1], y[n + 3], y[n + 4]
    el = r > p["l0"]
    cs = p["cs_ref"] * np.exp(-p["dHold"] / p["R"] * (1 / T - 1 / p["Tref"]))
    k = p["k_ref"] * np.exp(-p["E"] / p["R"] * (1 / T - 1 / p["Tref"]))
    beta = atadasi_tenyezo_szemcse(np.maximum(r, p["l0"]), p)[0]
    vr = -beta * p["M"] * (cs - cA) / p["rhosz"] * el
    Rold = np.sum(N * 4 * np.pi * r**2 * beta * el) * (cs - cA)
    rr = k * cA * cB
    mS = p["rhosz"] * 4 / 3 * np.pi * np.sum(N * r**3 * el)
    hokap = p["VF"] * p["rhoF"] * p["cpF"] + mS * p["cpS"]
    dT = (p["UA"] * (TH - T) + p["VF"] * rr * (-p["dHR"]) - Rold * p["dHold"]) / hokap
    dTH = (p["BH"] * p["rhoF"] * p["cpF"] * (p["TH0"] - TH) + p["UA"] * (T - TH)) / (p["VK"] * p["rhoF"] * p["cpF"])
    return np.concatenate([vr, [Rold / p["VF"] - rr, -rr, rr, dT, dTH]])

n = 40; rk = np.linspace(40e-6, 260e-6, n)
psi0 = np.exp(-(rk - 150e-6)**2 / (2 * (40e-6)**2)); m0 = 60.0
N = psi0 / np.sum(psi0 * p["rhosz"] * 4 / 3 * np.pi * rk**3) * m0; nA0 = m0 / p["M"]
print(f"szemcseszám N_t = {N.sum():.4g}, átlagos sugár {np.sum(N*rk)/N.sum()*1e6:.1f} µm, A összesen {nA0:.0f} mol, B {p['cB0']*p['VF']:.0f} mol")
y0 = np.concatenate([rk, [0, p["cB0"], 0, p["Tref"], p["TH0"]]])
tv = np.linspace(0, 3600, 361)
sol = solve_ivp(oldas_reaktor, [0, 3600], y0, t_eval=tv, args=(p, N), rtol=1e-7, atol=1e-10)
t, Y = sol.t, sol.y.T; R = Y[:, :n]; el = R > p["l0"]
VS = (R**3 * el) @ N * 4 / 3 * np.pi; Nt = el @ N; X = 1 - VS * p["rhosz"] / m0
i90, i99 = np.argmax(X >= 0.9), np.argmax(X >= 0.99); iT = np.argmax(Y[:, n + 3])
print(f"90 % oldódás: {t[i90]:.0f} s, 99 %: {t[i99]:.0f} s; max. T = {Y[iT, n+3]-273.15:.2f} °C (t = {t[iT]:.0f} s)")
im = np.argmax(Y[:, n]); print(f"max. cA = {Y[im, n]:.2f} mol/m3 (t = {t[im]:.0f} s)")
print(f"t = 3600 s: N_t = {Nt[-1]:.3g}, cA = {Y[-1, n]:.2f}, cB = {Y[-1, n+1]:.1f}, cC = {Y[-1, n+2]:.1f} mol/m3, T = {Y[-1, n+3]-273.15:.2f} °C")
print(f"anyagmérleg: {VS[-1]*p['rhosz']/p['M'] + p['VF']*(Y[-1, n] + Y[-1, n+2]):.2f} mol (kezdetben {nA0:.2f})")

fig, ax = plt.subplots(1, 3, figsize=(14, 3.6))
for tt in [0, 300, 900, 1800]:
    j = np.argmax(t >= tt); ok = el[j]; rj = R[j, ok]
    ax[0].plot(rj * 1e6, N[ok] / np.gradient(rj * 1e6), ".-", label=f"t = {tt} s")
ax[0].set_xlabel("r [µm]"); ax[0].set_ylabel("ψ(r,t) [1/µm]"); ax[0].legend()
ax[1].plot(t / 60, X, "k", t / 60, Y[:, n] / p["cs_ref"], "b--", t / 60, Y[:, n + 2] / (nA0 / p["VF"]), "r-.")
ax[1].legend(["feloldódott hányad", "c_A/c*", "c_C/(n_A0/V_F)"]); ax[1].set_xlabel("t [min]")
ax[2].plot(t / 60, Y[:, n + 3] - 273.15, "r", t / 60, Y[:, n + 4] - 273.15, "b--"); ax[2].legend(["reaktor", "köpeny"])
ax[2].set_xlabel("t [min]"); ax[2].set_ylabel("T [°C]"); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 17.3. példa – reakció nélkül

# %%
p0 = dict(p, k_ref=0.0)
s0 = solve_ivp(oldas_reaktor, [0, 3600], y0, t_eval=tv, args=(p0, N), rtol=1e-7, atol=1e-10)
R0 = s0.y[:n, -1]; VS0 = np.sum(N * R0**3 * (R0 > p["l0"])) * 4 / 3 * np.pi
print(f"reakció nélkül t = 3600 s: cA = {s0.y[n, -1]:.2f} mol/m3, feloldódott {m0 - VS0*p['rhosz']:.2f} kg ({100*(1 - VS0*p['rhosz']/m0):.1f} %)")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
b1, Sh1, Re1, v1 = atadasi_tenyezo_szemcse(100e-6, p)
print(f"17.1: v = {v1*1e3:.2f} mm/s, Re = {Re1:.3f}, Sh = {Sh1:.2f}, beta = {b1:.3e} m/s")
print(f"17.2: dT_ad = {nA0*(-p['dHR'] - p['dHold'])/(p['VF']*p['rhoF']*p['cpF']):.2f} K")
print(f"17.3: {p['cs_ref']*p['VF']*p['M']:.2f} kg")
print(f"17.4: N_t = {N.sum():.4g}, r3 = {(np.sum(N*rk**3)/N.sum())**(1/3)*1e6:.1f} µm")
f40 = lambda E: np.exp(-E / p["R"] * (1 / 313.15 - 1 / p["Tref"]))
print(f"17.5: c* = {p['cs_ref']*f40(p['dHold']):.1f} mol/m3, k = {p['k_ref']*f40(p['E']):.3e} m3/(mol s)")
