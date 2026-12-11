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
# # 7. fejezet – Tartózkodásiidő-eloszlás és áramlási modellek
#
# *A könyvben közölt MATLAB-kód (`matlab/ch07/fejezet07_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, trapezoid, cumulative_trapezoid
from scipy.optimize import minimize_scalar, minimize, brentq
from scipy.special import gammaln

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})
opts = dict(rtol=1e-9, atol=1e-12, method="RK45")

def rtd_fuggvenyek(t, c):
    A = trapezoid(c, t); E = c / A
    F = cumulative_trapezoid(E, t, initial=0); F = F / F[-1]
    tm = trapezoid(t * E, t); s2 = trapezoid((t - tm) ** 2 * E, t)
    Lam = np.where(F > 0.99, np.nan, E / np.maximum(1 - F, 1e-300))
    return dict(A=A, E=E, F=F, I=(1 - F) / tm, Lambda=Lam, tm=tm, s2=s2)

def kaszkad_E(t, N, tau):
    ti = tau / N
    E = np.exp((N - 1) * np.log(np.maximum(t, 1e-300)) - gammaln(N) - N * np.log(ti) - t / ti)
    if N == 1: E = np.where(t == 0, 1 / ti, E)
    return E

# %% [markdown]
# ## 7.1. példa – TKE és háromelemű kaszkád

# %%
t = np.linspace(0, 60, 6001)
for N in (1, 3):
    R = rtd_fuggvenyek(t, kaszkad_E(t, N, 3))
    print(f"N = {N}: terület = {R['A']:.4f}, t_átl = {R['tm']:.4f} h, s2 = {R['s2']:.4f} h^2")

# %% [markdown]
# ## 7.2. példa – kételemű kaszkád visszakeveredéssel

# %%
tt = np.arange(0, 40.001, 0.01)
for alfa in (0, 1, 2, 10):
    f = lambda t, c: [(0 + alfa * c[1]) - (1 + alfa) * c[0], (1 + alfa) * (c[0] - c[1])]
    c2 = solve_ivp(f, (0, 40), [1, 0], t_eval=tt, **opts).y[1]
    R = rtd_fuggvenyek(tt, c2); k = np.argmax(c2)
    print(f"alfa = {alfa:4.1f}: c2max = {c2[k]:.4f} (t = {tt[k]:.2f} h), t_átl = {R['tm']:.3f} h, s2 = {R['s2']:.3f} h^2, N_ekv = {R['tm']**2 / R['s2']:.2f}")
    plt.plot(tt, c2, label=f"alfa = {alfa}")
plt.xlim(0, 10); plt.legend(); plt.show()

# %% [markdown]
# ## 7.3. példa – modellazonosítás impulzusválaszból

# %%
tm_ = np.array([0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12.])
cm_ = np.array([0, 0.32, 0.92, 1.2, 1.42, 1.3, 1.15, 0.9, 0.75, 0.4, 0.25, 0.09, 0.05, 0.01, 0])
R = rtd_fuggvenyek(tm_, cm_)
print(f"terület = {R['A']:.4f}, t_átl = {R['tm']:.4f} h, s2 = {R['s2']:.4f} h^2, N = {R['tm']**2 / R['s2']:.3f}")
for N in (2, 3, 4):
    r = minimize_scalar(lambda tau: np.sum((R['A'] * kaszkad_E(tm_, N, tau) - cm_) ** 2), bounds=(1, 6), method="bounded")
    print(f"N = {N}: tau = {r.x:.4f} h, négyzetes hibaösszeg = {r.fun:.4f}")
r = minimize(lambda x: np.sum((R['A'] * kaszkad_E(tm_, x[0], x[1]) - cm_) ** 2), [3, 3], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10))
print(f"folytonos N: N = {r.x[0]:.3f}, tau = {r.x[1]:.4f} h, négyzetes hibaösszeg = {r.fun:.4f}")

# %% [markdown]
# ## 7.4. példa – 2A -> B reakció kaszkádban és TKE-ben

# %%
k, cbe = 2.5, 1.0
def kaszkad(t, c, V):
    cin = np.r_[cbe, c[:-1]]; return 1 / V * (cin - c) - k * c**2
ck = solve_ivp(kaszkad, (0, 8), np.zeros(3), args=(1.0,), **opts).y[:, -1]
ct = solve_ivp(kaszkad, (0, 8), [0.0], args=(3.0,), **opts).y[0, -1]
print("t = 8 h: kaszkád", ck.round(4), " TKE", round(ct, 4))
sst = lambda cin, ti: (-1 + np.sqrt(1 + 4 * k * ti * cin)) / (2 * k * ti)

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print("7.1: holttér", 1 - 2.4 / 3)
tmk = np.sqrt(R['s2']); tpk = R['tm'] - tmk
yk = np.where(tm_ >= tpk, R['A'] / tmk * np.exp(-(tm_ - tpk) / tmk), 0)
print(f"7.2: t_m = {tmk:.4f}, t_p = {tpk:.4f}, SSE = {np.sum((yk - cm_)**2):.4f}")
s2th = R['s2'] / R['tm'] ** 2
print(f"7.3: Pe = {brentq(lambda Pe: 2/Pe - 2/Pe**2 * (1 - np.exp(-Pe)) - s2th, 0.5, 50):.3f}")
tf = np.linspace(0, 40, 40001)
print(f"7.4: szegregált N=3 {trapezoid(cbe / (1 + k * cbe * tf) * kaszkad_E(tf, 3, 3), tf):.4f}, mért E {trapezoid(cbe / (1 + k * cbe * tm_) * R['E'], tm_):.4f}, dugó {cbe / (1 + 3 * k * cbe):.4f}")
for N in range(1, 11):
    c = cbe
    for i in range(N): c = sst(c, 3 / N)
    if c < 0.15: print(f"7.5: N = {N}, c = {c:.4f}"); break
