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
# # 20. fejezet – Polimerizációs reaktorok modellezése
#
# *A könyvben közölt MATLAB-kód (`matlab/ch20/fejezet20_peldak.m`) Python-változata.* Egységek: kmol, m3, h.

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def pmma_kinetika(T):
    A = np.array([4.51e17, 1.7712e9, 1.7712e9, 2.58372e13, 1.68228e12, 3.528e11])
    E = np.array([29330.27611, 4356.549154, 4356.549154, 17944.49221, 15692.17541, 701.4903984])
    kk = A * np.exp(-E / (1.987 * T))
    return dict(d=kk[0], i=kk[1], p=kk[2], tm=kk[3], ts=kk[4], td=kk[5], f=0.5)

def pmma_qssa(I, M, S, k):
    Ri = 2 * k["f"] * k["d"] * max(I, 0.0); l0 = np.sqrt(Ri / k["td"]); Tr = k["tm"] * M + k["ts"] * S
    l1 = (Ri + k["p"] * M * l0 + Tr * l0) / (Tr + k["td"] * l0)
    l2 = (Ri + k["p"] * M * (2 * l1 + l0) + Tr * l0) / (Tr + k["td"] * l0)
    return l0, l1, l2

def pmma_rhs(t, y, k, be=None, tau=None):
    I, M, S = y[:3]; l0, l1, l2 = pmma_qssa(I, M, S, k)
    Ri = 2 * k["f"] * k["d"] * I; Tr = k["tm"] * M + k["ts"] * S
    dy = np.array([-k["d"] * I, -(k["p"] + k["tm"]) * M * l0 - k["ts"] * S * l0 - Ri, -k["ts"] * S * l0,
                   Tr * l0 + k["td"] * l0**2, Tr * l1 + k["td"] * l0 * l1, Tr * l2 + k["td"] * l0 * l2])
    if be is not None:
        dy += (be - y) / tau
    return dy

def pmma_teljes(t, z, k):
    I, M, S, l0, l1, l2 = z[:6]; Ri = 2 * k["f"] * k["d"] * I; Tr = k["tm"] * M + k["ts"] * S
    return [-k["d"] * I, -(k["p"] + k["tm"]) * M * l0 - k["ts"] * S * l0 - Ri, -k["ts"] * S * l0,
            Ri - k["td"] * l0**2, Ri + k["p"] * M * l0 + Tr * (l0 - l1) - k["td"] * l0 * l1,
            Ri + k["p"] * M * (2 * l1 + l0) + Tr * (l0 - l2) - k["td"] * l0 * l2,
            Tr * l0 + k["td"] * l0**2, Tr * l1 + k["td"] * l0 * l1, Tr * l2 + k["td"] * l0 * l2]

Mw0, dHp = 100.12, -57.8e3
y0 = np.array([0.02, 4.0, 6.0, 0, 0, 0])
def futtat(k, y0, tv, **kw):
    s = solve_ivp(pmma_rhs, [tv[0], tv[-1]], y0, t_eval=tv, args=(k,) + tuple(kw.values()), rtol=1e-8, atol=1e-14)
    return s.t, s.y.T
def t99_kereses(t, X):
    i = np.argmax(X >= 0.99); return t[i-1] + (0.99 - X[i-1]) / (X[i] - X[i-1]) * (t[i] - t[i-1])

# %% [markdown]
# ## 20.1. példa – szakaszos reaktor 70 °C-on

# %%
k = pmma_kinetika(343.15)
print(f"70 °C: kd = {k['d']:.4f} 1/h, kp = {k['p']:.3e}, ktd = {k['td']:.3e} m3/(kmol h)")
t, Y = futtat(k, y0, np.linspace(0, 40, 4001)); X = 1 - Y[:, 1] / y0[1]
t99 = t99_kereses(t, X)
with np.errstate(invalid="ignore", divide="ignore"):
    DPn, DPw = Y[:, 4] / Y[:, 3], Y[:, 5] / Y[:, 4]
dn, dw = np.interp(t99, t[1:], DPn[1:]), np.interp(t99, t[1:], DPw[1:])
print(f"99 %-os konverzió: t = {t99:.2f} h")
print(f"ekkor: DPn = {dn:.0f}, DPw = {dw:.0f}, PDI = {np.interp(t99, t[1:], DPw[1:]/DPn[1:]):.2f}, Mn = {dn*Mw0:.0f}, Mw = {dw*Mw0:.0f} kg/kmol")
l0, l1, l2 = pmma_qssa(*y0[:3], k)
print(f"kezdeti pillanatnyi DPn = l1/l0 = {l1/l0:.0f}, élő gyökök: {l0:.2e} kmol/m3")
q = -dHp * k["p"] * Y[:, 1] * np.array([pmma_qssa(*Y[i, :3], k)[0] for i in range(len(t))]) / 3600
print(f"hőfejlődés: kezdetben {q[0]:.2f} kW/m3, 5 h után {np.interp(5, t, q):.2f} kW/m3; összesen {-dHp*y0[1]*0.99/1e3:.0f} MJ/m3")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(t, X, "k"); ax[0].set_xlabel("t [h]"); ax[0].set_ylabel("X_M")
ax[1].plot(t[1:], DPn[1:], "b", t[1:], DPw[1:], "r--"); ax[1].legend(["DP_n", "DP_w"]); ax[1].set_xlabel("t [h]"); plt.show()

# %% [markdown]
# ## 20.2. példa – a hőmérséklet hatása

# %%
for TC in [50, 60, 70]:
    kj = pmma_kinetika(TC + 273.15); tj, Yj = futtat(kj, y0, np.linspace(0, 400, 40001))
    Xj = 1 - Yj[:, 1] / y0[1]; i = np.argmax(Xj >= 0.99)
    print(f"{TC} °C: t99 = {tj[i]:6.1f} h, DPn = {Yj[i,4]/Yj[i,3]:5.0f}, PDI = {Yj[i,5]*Yj[i,3]/Yj[i,4]**2:.2f}, maradék iniciátor {100*Yj[i,0]/y0[0]:.1f} %")

# %% [markdown]
# ## 20.3. példa – folyamatos TKE

# %%
tau = t99
_, Yc = futtat(k, y0, np.array([0, 15 * tau]), be=y0, tau=tau); yc = Yc[-1]
print(f"TKE, tau = {tau:.2f} h: X = {1-yc[1]/y0[1]:.3f}, DPn = {yc[4]/yc[3]:.0f}, PDI = {yc[5]*yc[3]/yc[4]**2:.2f}, Mn = {yc[4]/yc[3]*Mw0:.0f} kg/kmol")
taus = [1, 2, 5, 10, 20, 50, 100]
XT = [1 - futtat(k, y0, np.array([0, 15 * ta]), be=y0, tau=ta)[1][-1, 1] / y0[1] for ta in taus]
print("tau [h]: " + "".join(f"{x:6g}" for x in taus)); print("X:       " + "".join(f"{x:6.3f}" for x in XT))
plt.semilogx(taus, XT, "bo-", label="TKE"); plt.semilogx(t[1:], X[1:], "k--", label="szakaszos")
plt.xlim(0.5, 100); plt.xlabel("τ, illetve t [h]"); plt.ylabel("X_M"); plt.legend(); plt.show()

# %% [markdown]
# ## 20.4. példa – a QSSA ellenőrzése

# %%
tt = [1e-3, 0.01, 0.1, 1, 5]
z0 = np.concatenate([y0[:3], [0, 0, 0], y0[3:]])
Z = solve_ivp(pmma_teljes, [0, 5], z0, t_eval=tt, args=(k,), method="Radau", rtol=1e-8, atol=1e-16).y.T
Yq = solve_ivp(pmma_rhs, [0, 5], y0, t_eval=tt, args=(k,), rtol=1e-8, atol=1e-14).y.T
print("teljes modell / QSSA:")
for i, ti in enumerate(tt):
    print(f"t = {ti:5.3f} h: l0 {Z[i,3]:.3e} / {pmma_qssa(*Z[i,:3], k)[0]:.3e}, X {1-Z[i,1]/y0[1]:.4f} / {1-Yq[i,1]/y0[1]:.4f}, "
          f"DPn {(Z[i,7]+Z[i,4])/(Z[i,6]+Z[i,3]):5.1f} / {Yq[i,4]/Yq[i,3]:5.1f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print(f"20.1: t1/2 = {np.log(2)/k['d']:.2f} h (70 °C), {np.log(2)/pmma_kinetika(333.15)['d']:.2f} h (60 °C)")
nu0 = k["p"] * y0[1] / np.sqrt(2 * k["f"] * k["d"] * y0[0] * k["td"]); print(f"20.2: nu = {nu0:.0f}")
inv = 1 / nu0 + k["tm"] / k["p"] + k["ts"] / k["p"] * y0[2] / y0[1]; print(f"20.3: DPn = {1/inv:.0f}")
print(f"20.4: dT_ad = {-dHp*y0[1]/1800:.0f} K")
y2 = y0.copy(); y2[0] *= 2; t2, Y2 = futtat(k, y2, np.linspace(0, 40, 4001)); X2 = 1 - Y2[:, 1] / y0[1]; i = np.argmax(X2 >= 0.99)
print(f"20.5: t99 = {t2[i]:.2f} h, DPn = {Y2[i,4]/Y2[i,3]:.0f}")
