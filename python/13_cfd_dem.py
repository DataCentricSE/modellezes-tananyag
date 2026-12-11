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
# # 13. fejezet – Gáz–szilárd kétfázisú áramlások: a CFD-DEM módszer
#
# *A könyvben közölt MATLAB-kód (`matlab/ch13/fejezet13_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

# %% [markdown]
# ## 13.1. példa – MacCormack-séma

# %%
def maccormack(N=100, dx=0.005, rho0=1.25, p0=1e5, vbe=10.0, gam=1.4, CFL=0.5, nlepes=800):
    U = np.vstack([np.full(N, rho0), np.zeros(N), np.full(N, p0 / (gam - 1))])
    def perem(U):
        U[0, 0], U[1, 0] = rho0, rho0 * vbe
        p1 = (gam - 1) * (U[2, 1] - U[1, 1] ** 2 / (2 * U[0, 1])); U[2, 0] = p1 / (gam - 1) + U[1, 0] ** 2 / (2 * U[0, 0])
        U[0, -1], U[1, -1] = U[0, -2], U[1, -2]; U[2, -1] = p0 / (gam - 1) + U[1, -1] ** 2 / (2 * U[0, -1])
        return U
    pr = lambda U: (gam - 1) * (U[2] - U[1] ** 2 / (2 * U[0]))
    F = lambda U: np.vstack([U[1], U[1] ** 2 / U[0] + pr(U), U[1] / U[0] * (U[2] + pr(U))])
    U = perem(U); t = 0.0
    for k in range(nlepes):
        p = pr(U); dt = CFL * dx / np.max(np.abs(U[1] / U[0]) + np.sqrt(gam * p / U[0])); t += dt
        Fk = F(U); Up = U.copy(); Up[:, 1:-1] -= dt / dx * (Fk[:, 1:-1] - Fk[:, :-2]); Up = perem(Up)
        Fp = F(Up); Un = U.copy(); Un[:, 1:-1] = 0.5 * (U[:, 1:-1] + Up[:, 1:-1]) - 0.5 * dt / dx * (Fp[:, 2:] - Fp[:, 1:-1])
        U = perem(Un)
    return np.arange(N) * dx, U[1] / U[0], pr(U), t
for n in (100, 300, 800):
    x, v, p, t = maccormack(nlepes=n)
    print(f"{n} lépés (t = {t * 1e3:.3f} ms): v(0,25 m) = {v[49]:.2f} m/s, p(be) - p(ki) = {p[1] - 1e5:.1f} Pa")
    plt.plot(x, v, label=f"{n} lépés")
plt.legend(); plt.show()

# %% [markdown]
# ## 13.2. példa – fluidizáció

# %%
ergun = lambda U, e, d, mu, rg: 150 * (1 - e) ** 2 * mu * U / (e**3 * d**2) + 1.75 * (1 - e) * rg * U**2 / (e**3 * d)
d, rhop, rhog, mu, emf = 0.5e-3, 2600.0, 1.2, 1.8e-5, 0.40
dpG = (1 - emf) * (rhop - rhog) * 9.81
Umf = brentq(lambda U: ergun(U, emf, d, mu, rhog) - dpG, 1e-4, 1)
Ar = rhog * (rhop - rhog) * 9.81 * d**3 / mu**2; Remf = np.sqrt(33.7**2 + 0.0408 * Ar) - 33.7
print(f"dpG = {dpG:.0f} Pa/m, Umf = {Umf:.4f} m/s, Wen–Yu {Remf * mu / (rhog * d):.4f} m/s, dp(0,5 m) = {dpG * 0.5:.0f} Pa")

# %% [markdown]
# ## 13.3. példa – részecske gázáramban

# %%
def drag(t, y, u):
    vr = u - y[1]; Re = max(rhog * abs(vr) * d / mu, 1e-12)
    CD = 24 / Re * (1 + 0.15 * Re**0.687) if Re < 1000 else 0.44
    m = rhop * np.pi * d**3 / 6; A = np.pi * d**2 / 4
    return [y[1], 0.5 * CD * rhog * A * abs(vr) * vr / m - 9.81 * (1 - rhog / rhop)]
vt = brentq(lambda v: drag(0, [0, -v], 0.0)[1], 0.01, 20)
print(f"v_t = {vt:.4f} m/s, Re = {rhog * vt * d / mu:.1f}")
for u in (0.5 * vt, 1.5 * vt):
    s = solve_ivp(drag, (0, 1), [0, 0], args=(u,), rtol=1e-8, atol=1e-10)
    print(f"u = {u:.3f}: v(1 s) = {s.y[1, -1]:+.4f}, z(1 s) = {s.y[0, -1]:+.3f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
c0 = np.sqrt(1.4e5 / 1.25); print(f"13.1: dt = {0.5 * 0.005 / (10 + c0):.3e} s")
for dx in (0.1e-3, 0.5e-3, 2e-3): print(f"13.2: d = {dx * 1e3} mm: Umf = {brentq(lambda U: ergun(U, emf, dx, mu, rhog) - dpG, 1e-6, 10):.4f}")
vS = (rhop - rhog) * 9.81 * d**2 / (18 * mu); print(f"13.3: v_Stokes = {vS:.3f} m/s, Re = {rhog * vS * d / mu:.1f}")
print(f"13.4: {ergun(Umf / 2, 0.40, d, mu, rhog):.0f} és {ergun(Umf / 2, 0.45, d, mu, rhog):.0f} Pa/m;  13.5: {50 * 9.81 / 0.1:.0f} Pa")
