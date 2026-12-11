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
# # 12. fejezet – Diszkrét elem módszer
#
# *A könyvben közölt MATLAB-kód (`matlab/ch12/fejezet12_peldak.m`) Python-változata.*
# A 12.2. példa véletlen kezdőpozíciói más generátorral eltérnek a könyvtől.

# %%
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
csill = lambda m, k, e: -2 * np.log(e) * np.sqrt(m * k) / np.sqrt(np.pi**2 + np.log(e) ** 2)

# %% [markdown]
# ## 12.1. példa – pattogó részecske

# %%
g, R, rho, k, e = 9.81, 0.002, 1700.0, 800.0, 0.6
m = rho * 4 / 3 * np.pi * R**3; eta = csill(m, k, e)
tc = np.pi / np.sqrt(k / m - (eta / (2 * m)) ** 2)
print(f"m = {m:.4e} kg, eta = {eta:.4e}, t_c = {tc:.3e} s")
dt, pz, vz = 1e-4, 0.008, 0.0; z = []; w = []
for i in range(3000):
    Fz = k * (R - pz) - eta * vz if pz < R else 0.0
    vz += (Fz / m - g) * dt; pz += vz * dt; z.append(pz); w.append(vz)
z, w = np.array(z), np.array(w)
cs = np.where((z[:-1] >= R) & (z[1:] < R))[0][0]; ki = np.where((z[:-1] < R) & (z[1:] >= R))[0][0]
print(f"v_be = {w[cs]:.4f}, v_ki = {w[ki]:.4f}, e_mért = {-w[ki] / w[cs]:.4f}, érintkezés {ki - cs} lépés")
plt.plot(np.arange(1, 3001) * dt, z * 1e3); plt.axhline(R * 1e3, color="k", ls="--"); plt.show()

# %% [markdown]
# ## 12.2. példa – leülepedés dobozban

# %%
def dem_erok(p, v, R, k, eta, eta_pp, fal):
    N = p.shape[1]; F = np.zeros((2, N))
    for n, delta in (((-1, 0), R - (p[0] - fal[0])), ((1, 0), R - (fal[1] - p[0])), ((0, -1), R - (p[1] - fal[2]))):
        n = np.array(n, float)[:, None]; j = delta > 0
        if j.any():
            vn = (n * v[:, j]).sum(0); F[:, j] -= n * (k * delta[j] + eta * vn)
    d = np.sqrt(((p[:, :, None] - p[:, None, :]) ** 2).sum(0)); np.fill_diagonal(d, np.inf)
    I, J = np.where(np.triu(d < 2 * R))
    for i, jj in zip(I, J):
        n = (p[:, jj] - p[:, i]) / d[i, jj]; vn = n @ (v[:, i] - v[:, jj])
        f = -n * (k * (2 * R - d[i, jj]) + eta_pp * vn); F[:, i] += f; F[:, jj] -= f
    return F

rng = np.random.default_rng(2026); N = 30; P = []
while len(P) < N:
    q = np.array([-0.018 + 0.036 * rng.random(), 0.01 + 0.04 * rng.random()])
    if all(np.linalg.norm(q - x) > 2.2 * R for x in P): P.append(q)
p = np.array(P).T; v = np.zeros_like(p); Ek = []
for i in range(15000):
    F = dem_erok(p, v, R, k, eta, csill(m / 2, k, e), (-0.02, 0.02, 0.0))
    v += (F / m + np.array([[0], [-g]])) * dt; p += v * dt; Ek.append(0.5 * m * (v**2).sum())
dd = np.sqrt(((p[:, :, None] - p[:, None, :]) ** 2).sum(0))[np.triu_indices(N, 1)]
print(f"E_mozg = {Ek[-1]:.2e} J; magasságok {p[1].min() * 1e3:.2f}–{p[1].max() * 1e3:.2f} mm; max. átfedés {max(0, 2 * R - dd.min()) * 1e6:.1f} µm")

# %% [markdown]
# ## 12.3. példa – az időlépés hatása

# %%
for f in (100, 20, 5, 2):
    dtx = tc / f; pz, vz, emax = R, -0.4, 0.0
    for i in range(round(5 * f)):
        Fz = 0.0
        if pz < R: Fz = k * (R - pz) - eta * vz; emax = max(emax, R - pz)
        vz += (Fz / m - g) * dtx; pz += vz * dtx
        if pz >= R and vz > 0: break
    print(f"dt = t_c/{f}: e_mért = {vz / 0.4:.4f}, max. átfedés {emax * 1e6:.2f} µm")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
for ex in (0.9, 0.6, 0.3): print(f"12.1: e = {ex}: eta = {csill(m, k, ex):.4e}, zeta = {csill(m, k, ex) / (2 * np.sqrt(m * k)):.4f}")
v0 = np.sqrt(2 * g * (0.008 - R)); print(f"12.2: delta_max = {v0 * np.sqrt(m / k) * 1e6:.2f} µm")
k2 = 1e5; e2 = csill(m, k2, e); tc2 = np.pi / np.sqrt(k2 / m - (e2 / (2 * m)) ** 2); print(f"12.3: t_c = {tc2:.3e} s")
print(f"12.4: e^2 = {e**2:.2f}, n > {np.log(0.01) / np.log(e**2):.2f};  12.5: {np.degrees(np.arctan(0.4)):.2f} fok")
