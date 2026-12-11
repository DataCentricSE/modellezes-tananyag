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
# # 10. fejezet – Szemcsemodellek
#
# *A könyvben közölt MATLAB-kód (`matlab/ch10/fejezet10_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

# %% [markdown]
# ## 10.1. példa – oldódás szakaszos tartályban

# %%
p = dict(k=2e-5, M=0.1, rho=2000.0, cs=1000.0, V=1.0, m0=50.0); r0 = 0.5e-3
p["Nsz"] = p["m0"] / (p["rho"] * 4 / 3 * np.pi * r0**3)
conc = lambda r, q: (q["m0"] - q["Nsz"] * q["rho"] * 4 / 3 * np.pi * np.maximum(r, 0) ** 3) / (q["M"] * q["V"])
f = lambda t, r, q: [-q["k"] * q["M"] * (q["cs"] - conc(r[0], q)) / q["rho"]]
ev = lambda t, r, q: r[0] - 1e-9; ev.terminal = True; ev.direction = -1
s = solve_ivp(f, (0, 2000), [r0], args=(p,), events=ev, rtol=1e-10, atol=1e-14, dense_output=True)
print(f"szemcseszám = {p['Nsz']:.3e}; teljes oldódás t = {s.t_events[0][0]:.1f} s; állandó hajtóerővel {p['rho'] * r0 / (p['k'] * p['M'] * p['cs']):.1f} s")
th = brentq(lambda t: s.sol(t)[0] - r0 / 2, 1, s.t_events[0][0])
print(f"a sugár felére csökken: t = {th:.1f} s, c = {conc(r0 / 2, p):.1f} mol/m3")

# %% [markdown]
# ## 10.2. példa – kifogyó mag modell

# %%
def magmodell(X, tau):
    X = np.atleast_1d(X)
    t = np.c_[tau[0] * X, tau[1] * (1 - 3 * (1 - X) ** (2 / 3) + 2 * (1 - X)), tau[2] * (1 - (1 - X) ** (1 / 3))]
    return np.c_[t, t.sum(1)]
rhoB, Rm, b, cA, kg, De, ks = 2e4, 5e-3, 1, 10, 0.05, 2e-6, 0.02
tau = [rhoB * Rm / (3 * b * kg * cA), rhoB * Rm**2 / (6 * b * De * cA), rhoB * Rm / (b * ks * cA)]
print("tau =", np.round(tau, 1), "összesen", round(sum(tau), 1))
print(magmodell([0.5, 0.9, 0.99], tau).round(1))

# %% [markdown]
# ## 10.3. példa – kvázihomogén szemcse

# %%
eta = lambda phi, alak: np.tanh(phi) / phi if alak == "lap" else 3 / phi**2 * (phi / np.tanh(phi) - 1)
def gomb_fd(R, kr, D, cs, n):
    h = R / n; r = np.arange(n + 1) * h; A = lil_matrix((n + 1, n + 1)); b = np.zeros(n + 1)
    A[0, 0] = -6 * D / h**2 - kr; A[0, 1] = 6 * D / h**2
    for i in range(1, n):
        rp, rm = r[i] + h / 2, r[i] - h / 2
        A[i, i - 1] = D * rm**2 / (r[i] ** 2 * h**2); A[i, i + 1] = D * rp**2 / (r[i] ** 2 * h**2)
        A[i, i] = -A[i, i - 1] - A[i, i + 1] - kr
    A[n, n] = 1; b[n] = cs
    return r, spsolve(A.tocsr(), b)
R, D, kr, cs = 3e-3, 1e-6, 1.0, 1.0
phi = R * np.sqrt(kr / D); r, c = gomb_fd(R, kr, D, cs, 400)
N = 4 * np.pi * R**2 * D * (3 * c[-1] - 4 * c[-2] + c[-3]) / (2 * (r[1] - r[0])); N0 = 4 / 3 * np.pi * R**3 * kr * cs
print(f"phi = {phi:.2f}; eta FD {N / N0:.4f}, analitikus {eta(phi, 'gomb'):.4f}; c(0) {c[0]:.4f} vs {phi / np.sinh(phi):.4f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
p2 = dict(p, cs=300.0)
s2 = solve_ivp(f, (0, 20000), [r0], args=(p2,), rtol=1e-10, atol=1e-14)
print(f"10.1: r = {s2.y[0, -1] * 1e3:.4f} mm, hányad {1 - (s2.y[0, -1] / r0) ** 3:.3f}")
tau2 = [rhoB * Rm / 2 / (3 * b * kg * cA), rhoB * (Rm / 2) ** 2 / (6 * b * De * cA), rhoB * Rm / 2 / (b * ks * cA)]
print(f"10.2: {np.round(tau2, 2)}, összesen {sum(tau2):.1f} s")
print(f"10.3: X = {brentq(lambda x: magmodell(x, tau)[0, 3] - 1000, 0.01, 0.999):.4f}")
phi9 = brentq(lambda x: eta(x, 'gomb') - 0.9, 0.1, 5); print(f"10.4: phi = {phi9:.4f}, R = {phi9 / np.sqrt(kr / D) * 1e3:.3f} mm")
print(f"10.5: {eta(1, 'lap'):.4f} {eta(3, 'gomb'):.4f} {eta(5, 'lap'):.4f} {eta(15, 'gomb'):.4f}")
