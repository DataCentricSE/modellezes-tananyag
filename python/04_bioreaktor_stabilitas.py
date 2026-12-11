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
# # 4. fejezet – Bioreaktorok: linearizálás és stabilitás
#
# *A könyvben közölt MATLAB-kód (`matlab/ch04/fejezet04_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
opts = dict(rtol=1e-9, atol=1e-11)
mumax, km, kI = 0.53, 0.12, 0.4545
monod = lambda S: mumax * S / (km + S)
inhib = lambda S: mumax * S / (km + S + kI * S**2)

def kemosztat(t, y, p):
    X, S = y; mu = p["mu"](S)
    return np.array([(mu - p["D"]) * X, p["D"] * (p["Sbe"] - S) - mu * X / p["Y"]])

def jacobi(f, y, h=1e-6):
    y = np.asarray(y, float); J = np.zeros((y.size, y.size))
    for j in range(y.size):
        e = np.zeros(y.size); e[j] = h * max(1, abs(y[j]))
        J[:, j] = (f(y + e) - f(y - e)) / (2 * e[j])
    return J

def stac_kemosztat(p):
    S = np.linspace(1e-6, p["Sbe"], 40001); g = p["mu"](S) - p["D"]
    Ss, Xs = [p["Sbe"]], [0.0]
    for k in np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]:
        s = brentq(lambda x: p["mu"](x) - p["D"], S[k], S[k + 1]); Ss.append(s); Xs.append(p["Y"] * (p["Sbe"] - s))
    return np.array(Xs), np.array(Ss)

# %% [markdown]
# ## 4.1. példa – dinamikus szimuláció (Monod)

# %%
p = dict(mu=monod, D=0.3, Sbe=4.0, Y=0.4)
s = solve_ivp(kemosztat, (0, 40), [0.1, 4.0], args=(p,), t_eval=np.arange(0, 40.01, 0.1), **opts)
print(f"t = 40 h: X = {s.y[0, -1]:.4f} g/l, S = {s.y[1, -1]:.4f} g/l")
plt.figure(figsize=(6, 3)); plt.plot(s.t, s.y.T); plt.legend(["X", "S"]); plt.xlabel("t [h]"); plt.show()

# %% [markdown]
# ## 4.2. példa – stacionárius állapotok és stabilitásuk

# %%
for nev, kin in (("Monod", monod), ("inhibíciós", inhib)):
    p["mu"] = kin; Xs, Ss = stac_kemosztat(p); print(nev)
    for X, S in zip(Xs, Ss):
        lam = np.linalg.eigvals(jacobi(lambda y: kemosztat(0, y, p), [X, S]))
        print(f"  X = {X:.4f}, S = {S:.4f}: sajátértékek {lam.round(4)} -> {'stabil' if np.all(lam.real < 0) else 'instabil'}")

# %% [markdown]
# ## 4.3. példa – linearizált modell

# %%
p["mu"] = monod; Xs, Ss = stac_kemosztat(p); ys = np.array([Xs[1], Ss[1]])
A = jacobi(lambda y: kemosztat(0, y, p), ys); B = np.array([[-ys[0], 0], [p["Sbe"] - ys[1], p["D"]]])
print("A =", A.round(4).tolist(), " B =", B.round(4).tolist())
dx = -np.linalg.solve(A, B @ [0, 0.4]); print("Sbe = 4,4: lineáris X, S =", (ys + dx).round(4))

# %% [markdown]
# ## 4.4. példa – ragadozó–zsákmány kemosztát

# %%
def ragadozo(t, y, q):
    S, x1, x2 = y
    mu1 = q["mu1max"] * S / (q["KS"] + S); mu2 = q["mu2max"] * x1 / (q["KX"] + x1)
    return np.array([q["D"] * (q["Sbe"] - S) - q["YS"] * mu1 * x1, -q["D"] * x1 + mu1 * x1 - q["YX"] * mu2 * x2, -q["D"] * x2 + mu2 * x2])

def stac_ragadozo(q):
    x1 = q["KX"] * q["D"] / (q["mu2max"] - q["D"]); mu1 = lambda S: q["mu1max"] * S / (q["KS"] + S)
    S = brentq(lambda S: q["D"] * (q["Sbe"] - S) - q["YS"] * mu1(S) * x1, 1e-9, q["Sbe"])
    return np.array([S, x1, (mu1(S) - q["D"]) * x1 / (q["YX"] * q["D"])])

q = dict(D=0.15, mu1max=0.8, KS=5.0, Sbe=30.0, YS=2.0, YX=1.5, KX=5.0)
fig, ax = plt.subplots(1, 3, figsize=(10, 3))
for k, m2 in enumerate((0.25, 0.35, 0.40)):
    q["mu2max"] = m2; ys = stac_ragadozo(q)
    lam = np.linalg.eigvals(jacobi(lambda y: ragadozo(0, y, q), ys))
    print(f"mu2max = {m2:.2f}: S, x1, x2 = {ys.round(3)}, sajátértékek {lam.round(4)}")
    s = solve_ivp(ragadozo, (0, 500), [30, 1, 1], args=(q,), **opts); ax[k].plot(s.y[1], s.y[2]); ax[k].set_title(f"mu2max = {m2}")
plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
Dkrit = mumax * 4 / (km + 4)
r = minimize_scalar(lambda D: -D * 0.4 * (4 - km * D / (mumax - D)), bounds=(0.01, Dkrit - 1e-6), method="bounded")
print(f"4.1: Dkrit = {Dkrit:.4f}, Dopt = {r.x:.4f}, Pmax = {-r.fun:.4f} g/(l h)")
p = dict(mu=monod, D=0.3, Sbe=4.0, Y=0.4); Xs, Ss = stac_kemosztat(p); y0 = np.array([Xs[1], Ss[1]])
A0 = jacobi(lambda y: kemosztat(0, y, p), y0); B0 = np.array([[-y0[0], 0], [4 - y0[1], 0.3]])
for dD in (0.03, 0.15):
    dx = -np.linalg.solve(A0, B0 @ [dD, 0]); S2 = km * (0.3 + dD) / (mumax - 0.3 - dD)
    print(f"4.2: D = {0.3 + dD:.2f}: lineáris {(y0 + dx).round(4)}, nemlineáris [{0.4 * (4 - S2):.4f} {S2:.4f}]")
print(f"4.3: {inhib(4):.4f} < D < {inhib(np.sqrt(km / kI)):.4f}")
q["mu2max"] = 0.35; lam = np.linalg.eigvals(jacobi(lambda y: ragadozo(0, y, q), stac_ragadozo(q))); lc = lam[np.abs(lam.imag) > 1e-9][0]
print(f"4.4: periódus = {2 * np.pi / abs(lc.imag):.2f} h, csillapodás = {-1 / lc.real:.2f} h")
f = lambda m2: max(np.linalg.eigvals(jacobi(lambda y: ragadozo(0, y, dict(q, mu2max=m2)), stac_ragadozo(dict(q, mu2max=m2)))).real)
print(f"4.5: Hopf-pont: mu2max = {brentq(f, 0.36, 0.40):.4f}")
