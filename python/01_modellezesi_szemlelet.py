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
# # 1. fejezet – Modellezési szemlélet és rendszermodellek
#
# *Modellezés (VEMKFOM458M) – a könyvben közölt MATLAB-kód (`matlab/ch01/fejezet01_peldak.m`)
# Python-változata; ugyanazokat az eredményeket adja.*
#
# 1. két sorba kötött tartály: állapottér-modell, irányíthatóság, megfigyelhetőség (1.2. példa),
# 2. reaktor–szeparátor kör recirkulációval: direkt iteráció és Wegstein-módszer (1.3. példa),
# 3. merev modell: az oregonátor (1.4. példa),
# 4. a feladatok ellenőrző számításai.

# %%
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

# %% [markdown]
# ## 1.2. példa – két sorba kötött tartály

# %%
def ket_tartaly(p):
    """dx/dt = A x + B u,  x = [h1, h2] (m),  u = q_be (m3/s)."""
    A = np.array([[-1 / (p["A1"] * p["R1"]), 0.0],
                  [1 / (p["A2"] * p["R1"]), -1 / (p["A2"] * p["R2"])]])
    B = np.array([[1 / p["A1"]], [0.0]])
    return A, B

p = dict(A1=2.0, A2=1.0, R1=50.0, R2=150.0)
A, B = ket_tartaly(p)
print("A =", A.round(6).tolist(), " B =", B.ravel().tolist())
print("sajátértékek [1/s]:", np.sort(np.linalg.eigvals(A)))
print("rang [B AB] =", np.linalg.matrix_rank(np.hstack([B, A @ B])))
for C in (np.array([[0, 1]]), np.array([[1, 0]])):
    print(f"C = {C.ravel().tolist()}: rang [C; CA] =", np.linalg.matrix_rank(np.vstack([C, C @ A])))

# %% [markdown]
# ## 1.3. példa – recirkulációs kör szakítással

# %%
def recirkulacio(R, p):
    return p["r"] * (1 - p["X"]) * (p["F0"] + R)

def direkt_iteracio(g, x0, tol, kmax):
    x, hist = x0, [x0]
    for k in range(1, kmax + 1):
        xn = g(x); hist.append(xn)
        if abs(xn - x) < tol:
            return xn, k, np.array(hist)
        x = xn
    return x, kmax, np.array(hist)

def wegstein(g, x0, tol, kmax):
    x1 = x0; g1 = g(x1); x2 = g1; nfun = 1; hist = [x1, x2]
    for _ in range(kmax):
        g2 = g(x2); nfun += 1
        s = (g2 - g1) / (x2 - x1); q = s / (s - 1)
        x3 = q * x2 + (1 - q) * g2; hist.append(x3)
        if abs(x3 - x2) < tol:
            return x3, nfun, np.array(hist)
        x1, g1, x2 = x2, g2, x3
    return x3, nfun, np.array(hist)

pr = dict(F0=100.0, X=0.25, r=0.98)
g = lambda R: recirkulacio(R, pr)
Rp = pr["r"] * (1 - pr["X"]) * pr["F0"] / (1 - pr["r"] * (1 - pr["X"]))
Rd, kd, hd = direkt_iteracio(g, 0.0, 1e-6, 500)
Rw, nw, hw = wegstein(g, 0.0, 1e-6, 50)
print(f"R (zárt alak) = {Rp:.4f} kmol/h")
print(f"direkt iteráció: R = {Rd:.4f}, {kd} iteráció")
print(f"Wegstein:        R = {Rw:.4f}, {nw} függvényhívás")
be = pr["F0"] + Rp
print(f"reaktorba: {be:.2f}, B termék: {pr['X']*be:.2f}, A veszteség: {(1-pr['r'])*(1-pr['X'])*be:.2f} kmol/h, "
      f"teljes konverzió: {pr['X']*be/pr['F0']:.4f}")

plt.figure(figsize=(6.2, 3))
plt.semilogy(abs(hd - Rp), "o-", ms=3, label="direkt iteráció")
plt.semilogy(np.maximum(abs(hw - Rp), 1e-14), "s-", ms=5, label="Wegstein")
plt.xlabel("iteráció"); plt.ylabel("|R_k - R*| [kmol/h]"); plt.legend(); plt.show()

# %% [markdown]
# ## 1.4. példa – az oregonátor (merev modell)

# %%
def oregonator(t, y):
    return [77.27 * (y[1] + y[0] * (1 - 8.375e-6 * y[0] - y[1])),
            (y[2] - (1 + y[0]) * y[1]) / 77.27,
            0.161 * (y[0] - y[2])]

y0 = [1.0, 2.0, 3.0]
for m in ("RK45", "BDF"):
    t0 = time.perf_counter()
    s = solve_ivp(oregonator, (0, 25), y0, method=m)
    print(f"[0, 25] {m}: {s.t.size - 1} lépés ({time.perf_counter() - t0:.2f} s), y(25) = {s.y[:, -1].round(4)}")
s = solve_ivp(oregonator, (0, 1000), y0, method="Radau", rtol=1e-8, atol=1e-8, dense_output=True)
tt = np.linspace(0, 1000, 200001); y1 = s.sol(tt)[0]
cs = np.where((y1[1:-1] > y1[:-2]) & (y1[1:-1] >= y1[2:]) & (y1[1:-1] > 1e4))[0] + 1
print("y1 csúcsai: t =", tt[cs].round(2), " periódus:", np.diff(tt[cs]).round(2), f" max y1 = {y1.max():.4g}")
plt.figure(figsize=(6.2, 3))
plt.semilogy(tt, s.sol(tt).T); plt.legend(["y1", "y2", "y3"]); plt.xlabel("t"); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
q = 0.01
hss = -np.linalg.solve(A, B.ravel() * q)
print(f"1.2: h1 = {hss[0]:.3f} m, h2 = {hss[1]:.3f} m")
sol = solve_ivp(lambda t, h: A @ h + B.ravel() * q, (0, 2000), [0, 0], rtol=1e-10, atol=1e-12, dense_output=True)
for i in (0, 1):
    print(f"1.2: 95% h{i+1}: t = {brentq(lambda x: sol.sol(x)[i] - 0.95 * hss[i], 10, 1900):.1f} s")

pr2 = dict(pr, r=0.95); g2 = lambda R: recirkulacio(R, pr2)
Rd2, kd2, _ = direkt_iteracio(g2, 0.0, 1e-6, 500); Rw2, nw2, _ = wegstein(g2, 0.0, 1e-6, 50)
print(f"1.3: R = {Rd2:.4f} kmol/h (direkt: {kd2}, Wegstein: {nw2}), teljes konverzió: {pr2['X']*(pr2['F0']+Rd2)/pr2['F0']:.4f}")

z, w0, K = 0.3, 0.5, 2.0
A5 = np.array([[0, 1], [-w0**2, -2 * z * w0]]); B5 = np.array([0, K * w0**2])
print("1.5: sajátértékek:", np.linalg.eigvals(A5).round(4))
s5 = solve_ivp(lambda t, x: A5 @ x + B5, (0, 60), [0, 0], t_eval=np.arange(0, 60.0001, 0.001), rtol=1e-10, atol=1e-12)
i = s5.y[0].argmax()
print(f"1.5: csúcs: t = {s5.t[i]:.3f} s, y = {s5.y[0, i]:.4f}, túllendülés = {(s5.y[0, i] - K) / K * 100:.1f} %")
