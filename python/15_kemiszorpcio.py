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
# # 15. fejezet – Anyagátadás kémiai reakcióval: kemiszorpció
#
# *A könyvben közölt MATLAB-kód (`matlab/ch15/fejezet15_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erf
from scipy.sparse import diags
from scipy.sparse.linalg import splu
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def film_reakcio(Ha, cs, cF, z=None):
    j0 = Ha * (cs / np.tanh(Ha) - cF / np.sinh(Ha))
    jd = Ha * (cs / np.sinh(Ha) - cF / np.tanh(Ha))
    prof = None if z is None else (cs * np.sinh(Ha * (1 - z)) + cF * np.sinh(Ha * z)) / (np.sinh(Ha) * cs)
    return j0, jd, prof

def gyorsitasi_tenyezo(Ha):
    Ha = np.asarray(Ha, float); kt = 4 * Ha**2 / np.pi
    Ef = Ha / np.tanh(Ha)
    Eh = np.sqrt(np.pi * kt) / 2 * ((1 + 1 / (2 * kt)) * erf(np.sqrt(kt)) + np.exp(-kt) / np.sqrt(np.pi * kt))
    return Ef, Eh, np.sqrt(1 + Ha**2)

# %% [markdown]
# ## 15.1. példa – koncentrációprofil a filmben

# %%
z = np.linspace(0, 1, 201)
for Ha in [0.1, 0.3, 1, 3, 10]:
    j0, jd, prof = film_reakcio(Ha, 1, 0, z)
    plt.plot(z, prof, label=f"Ha = {Ha:g}")
    print(f"Ha = {Ha:4.1f}: E = {j0:6.3f}, jd/j0 = {jd/j0:.4f}")
plt.xlabel("z = x/δ"); plt.ylabel("c_A/c_A*"); plt.legend(); plt.show()

# %% [markdown]
# ## 15.2. példa – dinamikus filmmodell reakcióval

# %%
def film_reakcio_dinamikus(D, k, delta, l, cs, n, dt, tveg):
    dx = delta / n; r = D * dt / dx**2; kd = k * dt; nl = int(round(tveg / dt)); q = D * dt / (l * dx)
    main = np.full(n, 1 + 2 * r + kd); main[-1] = 1 + q + kd
    low = np.full(n - 1, -r); low[-1] = -q
    A = splu(diags([low, main, np.full(n - 1, -r)], [-1, 0, 1], format="csc"))
    b0 = np.zeros(n); b0[0] = r * cs
    c = np.zeros(n); cF = np.zeros(nl + 1); j0 = np.full(nl + 1, np.nan)
    for i in range(nl):
        c = A.solve(c + b0); cF[i + 1] = c[-1]; j0[i + 1] = D * (3 * cs - 4 * c[0] + c[1]) / (2 * dx)
    return np.arange(nl + 1) * dt, cF, j0

D, k, l, cs = 1e-9, 0.1, 0.01, 1.0
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for i, (delta, tv) in enumerate([(1e-4, 100), (1e-3, 2500)]):
    beta = D / delta; Ha = delta * np.sqrt(k / D); w = 1 / l
    t, cF, j0 = film_reakcio_dinamikus(D, k, delta, l, cs, 100, 0.1, tv)
    a = w * beta * Ha / np.sinh(Ha) * cs; b = k + w * beta * Ha / np.tanh(Ha); cq = a / b * (1 - np.exp(-b * t))
    cn = w * beta * cs / (w * beta + k) * (1 - np.exp(-(w * beta + k) * t))
    print(f"delta = {delta*1e3:.1f} mm, Ha = {Ha:.0f}, t = {tv} s:")
    print(f"   cF = {cF[-1]:.3e} (dinamikus), {cq[-1]:.3e} (kvázistac.), {cn[-1]:.3e} (naiv)")
    print(f"   stac. cF = {a/b:.3e};  j0 = {j0[-1]:.3e} mol/(m2 s), kvázistac. {beta*film_reakcio(Ha, cs, cq[-1])[0]:.3e}")
    ax[i].semilogy(t[1:], cF[1:], "b", t[1:], cq[1:], "r--", t[1:], cn[1:], "k:")
    ax[i].set_title(f"δ = {delta*1e3:.1f} mm, Ha = {Ha:g}"); ax[i].set_xlabel("t [s]"); ax[i].set_ylim(1e-8, 1e-1)
ax[0].legend(["dinamikus", "kvázistac.", "naiv"]); plt.show()

# %% [markdown]
# ## 15.3. példa – gyorsítási tényező a három elmélet szerint

# %%
Ha = np.array([0.1, 0.3, 1, 2, 3, 10])
Ef, Eh, Ed = gyorsitasi_tenyezo(Ha)
print("   Ha     film   Higbie  Danckwerts")
for row in zip(Ha, Ef, Eh, Ed): print("%6.1f  %7.3f  %7.3f  %7.3f" % row)
Hs = np.logspace(-2, 2, 300); Ef, Eh, Ed = gyorsitasi_tenyezo(Hs)
plt.loglog(Hs, Ef, "b", Hs, Eh, "r--", Hs, Ed, "k:"); plt.xlabel("Ha"); plt.ylabel("E")
plt.legend(["film", "Higbie", "Danckwerts"]); plt.show()

# %% [markdown]
# ## 15.4. példa – CO2 abszorpciója NaOH-oldatban

# %%
k2, cOH, DA, DB, kL, cs = 8.0e3, 1.0, 1.9e-9, 5.3e-9, 1e-4, 3.4e-3
k1 = k2 * cOH; Ha = np.sqrt(k1 * DA) / kL; Einf = 1 + DB * cOH / (2 * DA * cs); Ed = np.sqrt(1 + Ha**2)
jA = Ed * kL * cs * 1e3
print(f"k1 = {k1:.0f} 1/s, Ha = {Ha:.1f}, E = {Ed:.1f}, E_inf = {Einf:.0f}")
print(f"j = {jA:.3e} mol/(m2 s); fizikai: {kL*cs*1e3:.3e} mol/(m2 s)")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
for k in [0.01, 50, 1e4]: print(f"15.1: k = {k:g} -> Ha = {np.sqrt(k*1.5e-9)/2e-4:.3f}")
print("15.2: E = %.3f / %.3f / %.3f" % tuple(float(e) for e in gyorsitasi_tenyezo(2.0)))
for H in [0.3, 1, 3]: print(f"15.3: Ha = {H:g}: {100*(1-1/np.cosh(H)):.1f} %")
print(f"15.4: A = {1/jA:.0f} m2; fizikai {1/(kL*cs*1e3):.0f} m2")
for k in [0.01, 1e3]:
    for s in [5, 20]: print(f"15.5: k = {k:g}, s = {s}: j/c* = {np.sqrt(2e-9*(s+k)):.3e} m/s")
