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
# # 2. fejezet – Mérlegegyenletek, diszkrét és folytonos rendszerek
#
# *A könyvben közölt MATLAB-kód (`matlab/ch02/fejezet02_peldak.m`) Python-változata;
# ugyanazokat az eredményeket adja.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
opts = dict(rtol=1e-10, atol=1e-12)

# %% [markdown]
# ## 2.1. példa – keverőtartály változó térfogattal

# %%
def keverotartaly(t, y, p):
    V, m = y
    return [p["qbe"] - p["qki"], p["qbe"] * p["cbe"] - p["qki"] * m / V]

p = dict(qbe=0.010, qki=0.006, cbe=50.0); V0, Vmax = 2.0, 5.0
ttel = (Vmax - V0) / (p["qbe"] - p["qki"])
t = np.linspace(0, ttel, 751)
s = solve_ivp(keverotartaly, (0, ttel), [V0, 0.0], args=(p,), t_eval=t, **opts)
c = s.y[1] / s.y[0]; dq = p["qbe"] - p["qki"]
can = p["cbe"] * (1 - (V0 / (V0 + dq * t)) ** (p["qbe"] / dq))
print(f"megtelés: t = {ttel:.0f} s;  c = {c[-1]:.4f} kg/m3 (zárt alak: {can[-1]:.4f})")
for ti in (100, 300, 500):
    print(f"t = {ti} s: V = {np.interp(ti, t, s.y[0]):.2f} m3, c = {np.interp(ti, t, c):.4f} kg/m3")
plt.figure(figsize=(6, 3)); plt.plot(t, c, label="numerikus"); plt.plot(t, can, "k:", label="zárt alak")
plt.xlabel("t [s]"); plt.ylabel("c [kg/m3]"); plt.legend(); plt.show()

# %% [markdown]
# ## 2.2. példa – tartálykaszkád és csőreaktor

# %%
Da = 2.0; N = np.array([1, 2, 3, 5, 10, 20, 50])
XN = 1 - (1 + Da / N) ** (-N.astype(float))
print("N =", N.tolist()); print("X =", XN.round(4).tolist()); print(f"csőreaktor: X = {1 - np.exp(-Da):.4f}")

# %% [markdown]
# ## 2.3. példa – axiális diszperziós csőreaktor (véges differenciák)

# %%
def axialis_diszperzio(Pe, Da, n):
    h = 1 / n; N = n + 1
    a = 1 / (Pe * h**2) + 1 / (2 * h); b = -2 / (Pe * h**2) - Da; d = 1 / (Pe * h**2) - 1 / (2 * h)
    M = diags([a * np.ones(N - 1), b * np.ones(N), d * np.ones(N - 1)], [-1, 0, 1], format="lil")
    r = np.zeros(N)
    M[0, 0] = b - a * 2 * h * Pe; M[0, 1] = a + d; r[0] = -a * 2 * h * Pe
    M[N - 1, N - 2] = a + d
    return np.linspace(0, 1, N), spsolve(M.tocsr(), r)

def wehner_wilhelm(Pe, Da):
    a = np.sqrt(1 + 4 * Da / Pe)
    return 1 - 4 * a * np.exp(Pe / 2) / ((1 + a) ** 2 * np.exp(a * Pe / 2) - (1 - a) ** 2 * np.exp(-a * Pe / 2))

plt.figure(figsize=(6, 3))
for Pe in (0.1, 1, 5, 20, 100):
    z, cz = axialis_diszperzio(Pe, Da, 400)
    print(f"Pe = {Pe:5.1f}: X (véges diff.) = {1 - cz[-1]:.4f}, X (zárt alak) = {wehner_wilhelm(Pe, Da):.4f}, c(0) = {cz[0]:.4f}")
    plt.plot(z, cz, label=f"Pe = {Pe}")
plt.plot(z, np.exp(-Da * z), "k--", label="dugattyúszerű"); plt.xlabel("z/L"); plt.ylabel("c/c_be"); plt.legend(); plt.show()
for n in (50, 100, 200, 400):
    print(f"Pe = 5, n = {n}: X = {1 - axialis_diszperzio(5, Da, n)[1][-1]:.5f}")

# %% [markdown]
# ## 2.4. példa – fűtött keverőtartály

# %%
rho, cp, V, q, Tbe, Tk, UA, Q = 1000.0, 4180.0, 2.0, 0.002, 15.0, 15.0, 800.0, 150e3
w = q * rho * cp + UA
Tss = (q * rho * cp * Tbe + UA * Tk + Q) / w; tau = rho * cp * V / w
print(f"Tss = {Tss:.2f} °C, tau = {tau:.1f} s, t95 = {tau * np.log(20):.0f} s")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
dq2 = 0.010 - 0.008; tt2 = (Vmax - V0) / dq2
print(f"2.1: megtelés {tt2:.0f} s, c = {50 * (1 - (V0 / Vmax) ** (0.010 / dq2)):.3f} kg/m3")
Nk = next(n for n in range(1, 200) if 1 - (1 + Da / n) ** (-n) >= 0.98 * (1 - np.exp(-Da)))
print(f"2.2: N = {Nk}")
print(f"2.3: X = {1 - axialis_diszperzio(2, 1, 400)[1][-1]:.4f} (zárt alak: {wehner_wilhelm(2, 1):.4f})")
print(f"2.4: Q = {w * 40 - (q * rho * cp * Tbe + UA * Tk):.0f} W")
