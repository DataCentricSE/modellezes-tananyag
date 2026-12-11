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
# # 14. fejezet – Fluid–fluid anyagátadás: film-, penetrációs és felületmegújulási elmélet
#
# *A könyvben közölt MATLAB-kód (`matlab/ch14/fejezet14_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

# %% [markdown]
# ## 14.1. példa – a film dinamikus modellje és a kvázistacionárius közelítés

# %%
def film_dinamikus(D, delta, l, cs, n, dt, tveg):
    """Implicit séma: film belső pontjai c_1..c_(n-1) és a főrész cF = c_n."""
    dx = delta / n; r = D * dt / dx**2; nl = int(round(tveg / dt))
    A = np.zeros((n, n)); b0 = np.zeros(n)
    for i in range(n - 1):
        A[i, i] = 1 + 2 * r
        if i > 0: A[i, i - 1] = -r
        A[i, i + 1] = -r
    b0[0] = r * cs
    q = D * dt / (l * dx); A[n - 1, n - 2] = -q; A[n - 1, n - 1] = 1 + q
    c = np.zeros(n); t = np.arange(nl + 1) * dt; cF = np.zeros(nl + 1)
    for k in range(nl):
        c = np.linalg.solve(A, c + b0); cF[k + 1] = c[-1]
    return t, cF

D, l, cs = 2e-9, 5e-3, 1.0
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for i, delta in enumerate([0.1e-3, 0.5e-3]):
    beta = D / delta; tau = l / beta
    t, cF = film_dinamikus(D, delta, l, cs, 20, 0.5, 5 * tau)
    cq = cs * (1 - np.exp(-beta / l * t))
    print(f"delta = {delta*1e3:.1f} mm: beta = {beta:.1e} m/s, tau = l/beta = {tau:.0f} s, delta^2/D = {delta**2/D:.1f} s")
    print(f"   t = tau: cF = {np.interp(tau, t, cF):.4f} (kvázistac. {np.interp(tau, t, cq):.4f}),"
          f" max. eltérés {np.max(np.abs(cF - cq)):.4f}")
    ax[i].plot(t, cF, "b", t, cq, "r--"); ax[i].set_title(f"δ = {delta*1e3:.1f} mm")
    ax[i].set_xlabel("t [s]"); ax[i].set_ylabel("c_F [mol/l]")
    ax[i].legend(["dinamikus filmmodell", "kvázistacionárius"])
plt.show()

# %% [markdown]
# ## 14.2. példa – az anyagátadási tényező a három elmélet szerint

# %%
D, delta, tcs, s = 1.9e-9, 2e-5, 0.1, 10.0
kfilm, kpen, kdan = D / delta, 2 * np.sqrt(D / (np.pi * tcs)), np.sqrt(D * s)
print(f"film (delta = {delta*1e6:g} µm): k_L = {kfilm:.2e} m/s")
print(f"penetráció (t* = {tcs} s): k_L = {kpen:.2e} m/s")
print(f"Danckwerts (s = {s:g} 1/s): k_L = {kdan:.2e} m/s")
D2 = 2.4e-9
print(f"O2/CO2 arány: film {D2/D:.3f}, penetráció és Danckwerts {np.sqrt(D2/D):.3f}")
tt = np.linspace(0.001, tcs, 400)
plt.figure(figsize=(6, 4))
plt.plot(tt, np.sqrt(D / (np.pi * tt)) * 1e3, "b", label="pillanatnyi (penetráció)")
plt.axhline(kpen * 1e3, color="r", ls="--", label="átlag t*-ig")
plt.axhline(kfilm * 1e3, color="k", ls=":", label="filmelmélet")
plt.ylim(0, 0.6); plt.xlabel("t [s]"); plt.ylabel("j/c* [mm/s]"); plt.legend(); plt.show()

# %% [markdown]
# ## 14.3. példa – kétfilm-elmélet: melyik fázis a meghatározó?

# %%
kL, kG = 1e-4, 1e-2
for nev, m in [("O2", 30), ("SO2", 0.025), ("NH3", 1e-3)]:
    RL, RG = 1 / kL, 1 / (m * kG); KL = 1 / (RL + RG)
    print(f"{nev:4s} m = {m:<6g}: K_L = {KL:.3e} m/s, folyadékoldali ellenállás {100*RL/(RL+RG):.1f} %")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
D = 1.9e-9
for kLm in [1e-5, 1e-4, 4e-4]:
    print(f"14.1: k_L = {kLm:.0e} m/s -> delta = {D/kLm*1e6:.1f} µm")
print(f"14.2: t* = {4*D/(np.pi*1e-8):.3f} s")
print(f"14.3: t90 = {5e-3/(2e-9/1e-4)*np.log(10):.0f} s, {5e-3/(2e-9/5e-4)*np.log(10):.0f} s")
s4 = 1e-8 / D; print(f"14.4: s = {s4:.2f} 1/s, átlagos életkor {1/s4:.3f} s")
m = 0.025; KL = 1 / (1 / kL + 1 / (m * kG)); cLi = kG * 0.1 / (kL + m * kG)
print(f"14.5: j = {KL*0.1/m:.3e} mol/(m2 s), c_L,i = {cLi:.3f} mol/m3, c_G,i = {m*cLi:.4f} mol/m3")
