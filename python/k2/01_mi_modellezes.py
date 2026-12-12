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
# # II. kötet, 1. fejezet – MI a modellezésben: surrogate modellek és kísérlettervezés
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch01/fejezet01_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110})

def halton(n, bazisok):
    H = np.zeros((n, len(bazisok)))
    for j, b in enumerate(bazisok):
        for i in range(1, n + 1):
            f, r, k = 1.0, 0.0, i
            while k > 0:
                f /= b; r += f * (k % b); k //= b
            H[i - 1, j] = r
    return H

NU = np.array([[0, 1], [-1, -1], [-3, -1], [1, 1], [1, 0]])
def sebesseg(p, T):
    p = np.maximum(p, 0); pCO, pCO2, pH2, pH2O, pM = p; pH2 = max(pH2, 1.0)
    ads = 1 + 3453.38 * pH2O / pH2 + 1.578e-3 * np.exp(2068.44 / T) * np.sqrt(pH2) + 6.62e-16 * np.exp(14928.915 / T) * pH2O
    r1 = (1.07e-13 * np.exp(4413.76 / T) * pCO2 * pH2 - 4.182e7 * np.exp(-2645.966 / T) * pM * pH2O / pH2**2) / ads**3
    r2 = (122 * np.exp(-11398.24 / T) * pCO2 - 1.1412 * np.exp(-6624.98 / T) * pCO * pH2O / pH2) / ads
    return np.array([r1, r2])
F0 = 36500 * np.array([0.10, 0.08, 0.80, 0.004, 0.016]); W = 7900 * np.pi * 0.04**2 / 4 * 12 * 1775 * 0.6
def metanol_S(TC, Pb):
    out = []
    for T, P in zip(np.ravel(TC), np.ravel(Pb)):
        f = lambda x, F: W * 3600 * NU @ sebesseg(P * 1e5 * F / F.sum(), T + 273.15)
        Fe = solve_ivp(f, [0, 1], F0, method="BDF", rtol=1e-7, atol=1e-6).y[:, -1]; out.append(Fe[4] / Fe[0])
    return np.array(out)

def rbf_illeszt(X, y, epsl):
    r2 = ((X[:, None, :] - X[None, :, :])**2).sum(-1); loo = []
    for e in epsl:
        Ai = np.linalg.inv(np.exp(-e**2 * r2)); loo.append(np.sqrt(np.mean((Ai @ y / np.diag(Ai))**2)))
    e = epsl[int(np.argmin(loo))]
    return np.linalg.solve(np.exp(-e**2 * r2), y), e, np.array(loo)
def rbf_ertek(x, X, w, e):
    return np.exp(-e**2 * ((x[:, None, :] - X[None, :, :])**2).sum(-1)) @ w

# %% [markdown]
# ## 1.1. példa – surrogate modell

# %%
H = halton(30, [2, 3]); Tt, Pt = 220 + 60 * H[:, 0], 50 + 100 * H[:, 1]
St = metanol_S(Tt, Pt)
Tg, Pg = np.meshgrid(np.arange(220, 281, 10), np.arange(50, 151, 20)); Sg = metanol_S(Tg.ravel(order="F"), Pg.ravel(order="F"))
skal = lambda T, P: np.column_stack([(np.ravel(T) - 220) / 60, (np.ravel(P) - 50) / 100])
kv = lambda U: np.column_stack([np.ones(len(U)), U, U**2, U[:, 0] * U[:, 1]])
b = np.linalg.lstsq(kv(skal(Tt, Pt)), St, rcond=None)[0]
w, ep, loo = rbf_illeszt(skal(Tt, Pt), St, [1, 2, 3, 4, 6, 8])
Ug = skal(Tg.ravel(order="F"), Pg.ravel(order="F")); Sq, Sr = kv(Ug) @ b, rbf_ertek(Ug, skal(Tt, Pt), w, ep)
print(f"tanító pontok: 30, validációs pontok: 42, S tartománya: {Sg.min():.2f} ... {Sg.max():.2f}")
print(f"másodfokú felület:  RMSE = {np.sqrt(np.mean((Sq-Sg)**2)):.3f}, max. hiba = {np.abs(Sq-Sg).max():.3f}")
print(f"RBF (eps = {ep:g}):      RMSE = {np.sqrt(np.mean((Sr-Sg)**2)):.3f}, max. hiba = {np.abs(Sr-Sg).max():.3f}")
print("   LOO-RMSE az eps = 1, 2, 3, 4, 6, 8 értékekre: " + " ".join(f"{x:.2f}" for x in loo))
Tf, Pf = np.meshgrid(np.linspace(220, 280, 121), np.linspace(50, 150, 101))
Sf = rbf_ertek(skal(Tf.ravel(order="F"), Pf.ravel(order="F")), skal(Tt, Pt), w, ep); im = np.argmax(Sf)
To, Po = Tf.ravel(order="F")[im], Pf.ravel(order="F")[im]
print(f"RBF-optimum: T = {To:.1f} °C, P = {Po:.0f} bar, S_surr = {Sf[im]:.2f}, S_valódi = {metanol_S([To], [Po])[0]:.2f}")
plt.contourf(Tf, Pf, Sf.reshape(Tf.shape, order="F"), 15); plt.colorbar(); plt.plot(Tt, Pt, "ko", mfc="w"); plt.plot(To, Po, "r*", ms=14)
plt.xlabel("T [°C]"); plt.ylabel("P [bar]"); plt.show()

# %% [markdown]
# ## 1.2. példa – a surrogate szekvenciális finomítása az optimum közelében

# %%
Tv, Pv = Tf.ravel(order="F"), Pf.ravel(order="F"); Ti, Pi, Si = Tt.copy(), Pt.copy(), St.copy(); naplo = []
print(f"{'lépés':6s} {'T [°C]':>8s} {'P [bar]':>8s} {'S_surr':>8s} {'S_valódi':>9s} {'eddigi max':>9s}")
for it in range(1, 11):
    wi, epi, _ = rbf_illeszt(skal(Ti, Pi), Si, [1, 2, 3, 4, 6, 8])
    Sfi = rbf_ertek(skal(Tv, Pv), skal(Ti, Pi), wi, epi); ii = np.argmax(Sfi)
    if np.min(np.sum((skal(Ti, Pi) - skal(Tv[ii], Pv[ii])) ** 2, 1)) < 1e-8: break
    Sv = metanol_S([Tv[ii]], [Pv[ii]])[0]
    Ti, Pi, Si = np.append(Ti, Tv[ii]), np.append(Pi, Pv[ii]), np.append(Si, Sv); naplo.append([Tv[ii], Pv[ii], Sfi[ii], Sv])
    print(f"{it:<6d} {Tv[ii]:8.1f} {Pv[ii]:8.0f} {Sfi[ii]:8.3f} {Sv:9.3f} {Si.max():9.3f}")
ib = np.argmax(Si); Te = np.arange(254, 261.01, 0.5); Se = metanol_S(Te, np.full(len(Te), 150.0))
print(f"{len(Si)} szimuláció után a legjobb pont: T = {Ti[ib]:.1f} °C, P = {Pi[ib]:.0f} bar, S = {Si[ib]:.3f}")
print(f"ellenőrzés a valódi modellel (P = 150 bar, T = 254...261 °C, 0,5 °C lépés): maximum {Se.max():.3f}, T = {Te[Se.argmax()]:.1f} °C")
naplo = np.array(naplo); plt.plot(naplo[:, 2], "b-o", label="surrogate"); plt.plot(naplo[:, 3], "r-s", label="valódi modell")
plt.xlabel("finomító lépés"); plt.ylabel("S az optimumjelöltben"); plt.legend(); plt.show()

# %% [markdown]
# ## 1.3. példa – Fisher-információ és D-optimális terv

# %%
th = [0.5, 0.2]
Sf_ = lambda D: th[1] * D / (th[0] - D)
gr = lambda D: np.column_stack([-th[1] * D / (th[0] - D)**2, D / (th[0] - D)])
sig = lambda D: np.sqrt(0.01**2 + (0.05 * Sf_(D))**2)
F = lambda D: gr(D).T @ np.diag(1 / sig(D)**2) @ gr(D)
Dl = np.round(np.arange(0.05, 0.4501, 0.01), 2); best, Dopt = -np.inf, None
for a in Dl:
    for c in Dl[Dl > a]:
        d = np.linalg.det(F(np.array([a] * 4 + [c] * 4)))
        if d > best: best, Dopt = d, (a, c)
tervek = [(np.arange(1, 9) * 0.05, "egyenletes, 8 pont"), (np.array([0.05] * 4 + [0.45] * 4), "szélső 2 x 4 pont"),
          (np.array([Dopt[0]] * 4 + [Dopt[1]] * 4), f"D-opt. {Dopt[0]:.2f}/{Dopt[1]:.2f}")]
print(f"{'terv':20s} {'det(F)':>10s} {'tr(V)':>10s} {'max eig V':>10s} {'sd(mu)':>9s} {'sd(Ks)':>9s} {'rho':>7s}")
for D, n in tervek:
    V = np.linalg.inv(F(D)); sd = np.sqrt(np.diag(V))
    print(f"{n:20s} {np.linalg.det(F(D)):10.3e} {np.trace(V):10.3e} {np.linalg.eigvalsh(V).max():10.3e} {sd[0]:9.4f} {sd[1]:9.4f} {V[0,1]/sd.prod():7.3f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
U15 = skal(Tt[:15], Pt[:15]); w15, e15, _ = rbf_illeszt(U15, St[:15], [1, 2, 3, 4, 6, 8])
print(f"1.1: 15 pont: RBF RMSE = {np.sqrt(np.mean((rbf_ertek(Ug, U15, w15, e15)-Sg)**2)):.3f} (eps = {e15:g}); "
      f"másodfokú RMSE = {np.sqrt(np.mean((kv(Ug) @ np.linalg.lstsq(kv(U15), St[:15], rcond=None)[0]-Sg)**2)):.3f}")
k3 = lambda U: np.column_stack([kv(U), U**3, U[:, 0]**2 * U[:, 1], U[:, 0] * U[:, 1]**2]); U = skal(Tt, Pt); e2 = e3 = 0
for i in range(30):
    m = np.arange(30) != i
    e2 += (kv(U[[i]]) @ np.linalg.lstsq(kv(U[m]), St[m], rcond=None)[0] - St[i])[0]**2
    e3 += (k3(U[[i]]) @ np.linalg.lstsq(k3(U[m]), St[m], rcond=None)[0] - St[i])[0]**2
print(f"1.2: LOO-RMSE: másodfokú {np.sqrt(e2/30):.3f}, harmadfokú {np.sqrt(e3/30):.3f}")
V = np.linalg.inv(F(np.array([0.40, 0.42, 0.44, 0.46] * 2))); sd = np.sqrt(np.diag(V))
print(f"1.3: csak nagy D: rho = {V[0,1]/sd.prod():.3f}, sd = {sd[0]:.4f} / {sd[1]:.4f}")
Sqf = kv(skal(Tf.ravel(order="F"), Pf.ravel(order="F"))) @ b; iq = np.argmax(Sqf)
Tq, Pq = Tf.ravel(order="F")[iq], Pf.ravel(order="F")[iq]
print(f"1.4: másodfokú optimum: T = {Tq:.1f} °C, P = {Pq:.0f} bar, S_surr = {Sqf[iq]:.2f}, S_valódi = {metanol_S([Tq],[Pq])[0]:.2f}")
pd_ = lambda X: np.sqrt(((X[:, None] - X[None])**2).sum(-1))[np.triu_indices(len(X), 1)]
R = np.column_stack([np.repeat(np.arange(6) / 5, 5), np.tile(np.arange(5) / 4, 6)])
print(f"1.5: minimális távolság: Halton {pd_(H).min():.3f}, rács {pd_(R).min():.3f}")
