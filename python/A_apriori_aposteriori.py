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
# # A függelék – A priori és a posteriori modell: kemosztát-projekt
#
# *A könyvben közölt MATLAB-kód (`matlab/chA/fejezetA_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize, minimize_scalar
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def monod_stac(D, th, Sbe):
    D = np.asarray(D, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        S = th[1] * D / (th[0] - D)
    S = np.where((D >= th[0]) | (S > Sbe), Sbe, S)
    return th[2] * (Sbe - S), S

# %% [markdown]
# ## Mérési adatok

# %%
th0, Sbe = np.array([0.5, 0.2, 0.5]), 10.0
D = np.arange(1, 9) * 0.05
eX = np.array([0.04, -0.06, 0.03, 0.05, -0.04, 0.02, -0.03, 0.06])
eS = np.array([0.05, -0.04, 0.06, -0.03, 0.04, -0.05, 0.07, -0.06])
X0, S0 = monod_stac(D, th0, Sbe); Xm, Sm = X0 + eX, S0 * (1 + eS)
print("  D [1/h]   X [g/l]   S [g/l]")
for r in zip(D, Xm, Sm): print("%8.2f %9.3f %9.4f" % r)

# %% [markdown]
# ## A posteriori és a priori modell

# %%
pX, pP = np.polyfit(D, Xm, 2), np.polyfit(D, D * Xm, 3)
print(f"X(D) = {pX[0]:.3f} D^2 {pX[1]:+.3f} D {pX[2]:+.3f};  maradék szórás {np.std(Xm - np.polyval(pX, D), ddof=1):.3f} g/l")
c = np.polyfit(1 / Sm, 1 / D, 1); th_lin = np.array([1 / c[1], c[0] / c[1], np.mean(Xm / (Sbe - Sm))])
print(f"linearizált becslés: mu_max = {th_lin[0]:.4f} 1/h, Ks = {th_lin[1]:.4f} g/l, Y = {th_lin[2]:.4f}")
def J(lth):
    X, S = monod_stac(D, np.exp(lth), Sbe); return np.sum((X - Xm)**2) + np.sum((np.log(S) - np.log(Sm))**2)
th = np.exp(minimize(J, np.log(th_lin), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000, maxfev=20000)).x)
print(f"becsült paraméterek: mu_max = {th[0]:.4f} 1/h, Ks = {th[1]:.4f} g/l, Y = {th[2]:.4f}")
print("(valódi értékek:     0.5, 0.2, 0.5)")

# %% [markdown]
# ## Előrejelzés

# %%
Dk = np.array([0.30, 0.45, 0.48, 0.50])
print("   D    valódi X   a priori   polinom")
for r in zip(Dk, monod_stac(Dk, th0, Sbe)[0], monod_stac(Dk, th, Sbe)[0], np.polyval(pX, Dk)): print("%5.2f %9.3f %10.3f %9.3f" % r)
for nev, t in [("a priori", th), ("valódi  ", th0)]:
    Dopt = t[0] * (1 - np.sqrt(t[1] / (t[1] + Sbe)))
    print(f"{nev}: kimosódás D_c = {t[0]*Sbe/(t[1]+Sbe):.3f} 1/h, optimum D = {Dopt:.3f} 1/h, D*X = {Dopt*monod_stac(Dopt, t, Sbe)[0]:.3f} g/(l h)")
r = minimize_scalar(lambda d: -np.polyval(pP, d), bounds=(0.05, 0.6), method="bounded")
print(f"polinom:  optimum D = {r.x:.3f} 1/h, D*X = {np.polyval(pP, r.x):.3f} g/(l h)")
Ds = np.linspace(0, 0.55, 300)
plt.plot(Ds, monod_stac(Ds, th0, Sbe)[0], "k", Ds, monod_stac(Ds, th, Sbe)[0], "b--", Ds, np.polyval(pX, Ds), "r-.")
plt.plot(D, Xm, "ko", mfc="w"); plt.ylim(-1, 6); plt.xlabel("D [1/h]"); plt.ylabel("X [g/l]")
plt.legend(["valódi", "a priori", "polinom", "mérések"]); plt.show()
