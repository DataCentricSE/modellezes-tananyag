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
# # 5. fejezet – Nemlineáris dinamika: bifurkáció és káosz
#
# *A könyvben közölt MATLAB-kód (`matlab/ch05/fejezet05_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
opts = dict(rtol=1e-10, atol=1e-12, method="RK45")

def logisztikus(alfa, n0, N):
    n = np.empty(N + 1); n[0] = n0
    for k in range(N):
        n[k + 1] = alfa * n[k] * (1 - n[k])
    return n

# %% [markdown]
# ## 5.1. példa – a logisztikus leképezés

# %%
fig, ax = plt.subplots(2, 4, figsize=(12, 5))
for i, alfa in enumerate((2.95, 3.2, 3.5, 3.75)):
    n = logisztikus(alfa, 0.2, 100)
    print(f"alfa = {alfa:.2f}: n* = {1 - 1/alfa:.4f}, g'(n*) = {2 - alfa:6.3f};  n_97..n_100 =", " ".join(f"{v:.4f}" for v in n[-4:]))
    ax[0, i].plot(n, ".-", ms=3); ax[0, i].set_title(f"alfa = {alfa}")
    x = np.linspace(0, 1, 200); ax[1, i].plot(x, alfa * x * (1 - x), x, x, "k--")
    m = n[:60]; ax[1, i].plot(np.repeat(m, 2)[1:-1], np.repeat(m[1:], 2), "r", lw=0.7)
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 5.2. példa – bifurkációs diagram és Ljapunov-exponens

# %%
alfa = np.linspace(2.5, 4, 1501); Natm, Nrajz = 500, 200
nb = np.empty((Nrajz, alfa.size)); lyap = np.empty(alfa.size)
for j, a in enumerate(alfa):
    n = logisztikus(a, 0.2, Natm + Nrajz)
    nb[:, j] = n[Natm + 1:]
    lyap[j] = np.mean(np.log(np.abs(a * (1 - 2 * n[Natm:-1]))))
for a in (3.2, 3.5, 3.56, 3.75, 3.83):
    j = np.argmin(np.abs(alfa - a))
    print(f"alfa = {alfa[j]:.3f}: {np.unique(np.round(nb[:, j], 5)).size:3d} különböző érték, Ljapunov-exponens = {lyap[j]:7.4f}")
fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ax[0].plot(np.tile(alfa, (Nrajz, 1)), nb, "k,"); ax[1].plot(alfa, lyap); ax[1].axhline(0, color="k", ls="--"); ax[1].set_ylim(-1.5, 1)
plt.show()

# %% [markdown]
# ## 5.3–5.4. példa – a Lorenz-modell

# %%
sigma, b = 10.0, 8 / 3
lorenz = lambda t, x, r: [sigma * (x[1] - x[0]), r * x[0] - x[1] - x[0] * x[2], -b * x[2] + x[0] * x[1]]
jac = lambda x, r: np.array([[-sigma, sigma, 0], [r - x[2], -1, -x[0]], [x[1], x[0], -b]])
for r in (0.5, 21, 28):
    xs = [np.zeros(3)] + ([] if r <= 1 else [np.array([s * np.sqrt(b * (r - 1)), s * np.sqrt(b * (r - 1)), r - 1]) for s in (1, -1)])
    for x in xs:
        lam = np.linalg.eigvals(jac(x, r)); lam = lam[np.argsort(lam.real)]
        print(f"r = {r}: x_s = {x.round(3)}, sajátértékek {lam.round(4)}")

# %%
fig, ax = plt.subplots(1, 4, figsize=(13, 3))
for i, (r, x0, tv) in enumerate([(0.5, [0, 1, 0], 10), (21, [0, -1, 0], 40), (21, [-20, 10, 8], 50), (21, [-20, 10, 10], 50)]):
    s = solve_ivp(lorenz, (0, tv), x0, args=(r,), **opts)
    print(f"r = {r}, x0 = {x0}, t = {tv}: x = {s.y[:, -1].round(2)}")
    ax[i].plot(s.y[0], s.y[2], lw=0.7); ax[i].set_title(f"r = {r}, x0 = {x0}", fontsize=8)
plt.show()
te = np.arange(0, 40.001, 0.01)
xa = solve_ivp(lorenz, (0, 40), [0, 1, 0], args=(28,), t_eval=te, **opts).y
xb = solve_ivp(lorenz, (0, 40), [1e-8, 1, 0], args=(28,), t_eval=te, **opts).y
d = np.linalg.norm(xa - xb, axis=0)
print(f"r = 28: a két pálya távolsága t = {te[np.argmax(d > 1)]:.2f}-nél éri el az 1-et")
plt.semilogy(te, d); plt.xlabel("t"); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
a = 3.2; n12 = ((a + 1) + np.array([-1, 1]) * np.sqrt((a + 1) * (a - 3))) / (2 * a)
print("5.1:", n12.round(4), "g'g' =", round(a**2 * np.prod(1 - 2 * n12), 4), " stabil, ha alfa <", round(1 + np.sqrt(6), 4))
for a in (3.5, 3.75):
    n = logisztikus(a, 0.2, 100500); print(f"5.2: alfa = {a}: Ljapunov-exponens = {np.mean(np.log(np.abs(a * (1 - 2 * n[500:-1])))):.4f}")
f = lambda r: max(np.linalg.eigvals(jac([np.sqrt(b * (r - 1))] * 2 + [r - 1], r)).real)
print(f"5.3: r_H = {brentq(f, 20, 30):.4f}, képlet: {sigma * (sigma + b + 3) / (sigma - b - 1):.4f}")
d0 = 1e-8; xa = solve_ivp(lorenz, (0, 10), [0, 1, 0], args=(28,), **opts).y[:, -1]; xb = xa + [d0, 0, 0]; S = 0
for m in range(200):
    xa = solve_ivp(lorenz, (0, 1), xa, args=(28,), **opts).y[:, -1]
    xb = solve_ivp(lorenz, (0, 1), xb, args=(28,), **opts).y[:, -1]
    dm = np.linalg.norm(xb - xa); S += np.log(dm / d0); xb = xa + (xb - xa) * d0 / dm
print(f"5.4: Ljapunov-exponens = {S / 200:.2f}")
for h in (0.5, 1.5, 2.2, 2.7):
    n = np.empty(201); n[0] = 0.1
    for k in range(200): n[k + 1] = n[k] + h * n[k] * (1 - n[k])
    v = np.unique(np.round(n[-32:], 4)); print(f"5.5: h = {h}: {v if v.size <= 8 else str(v.size) + ' különböző érték'}")
