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
# # 3. fejezet – Részletes és redukált modellek
#
# *Modellezés (VEMKFOM458M) – gyakorló notebook a könyv 3. fejezetéhez.*
#
# A notebook a fejezet összes számpéldáját és ábráját előállítja:
#
# 1. a $\mathrm{B}\rightleftharpoons\mathrm{C}$, $\mathrm{B}\to\mathrm{D}$ reakciórendszer részletes modellje (3.1. példa),
# 2. az explicit Euler-módszer stabilitása merev rendszeren (3.2. példa, 3.2. feladat),
# 3. a gyors (RM1) és a lassú (RM2) redukált modell (3.3. példa, 3.3. feladat),
# 4. az enzimkinetikai modell és a Michaelis–Menten-közelítés (3.4. példa, 3.4–3.5. feladat).
#
# A `# <<név>>` alakú megjegyzések a könyvbe átvett kódrészleteket jelölik; a futást nem befolyásolják.

# %%
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

ABRA = os.path.join("..", "konyv", "abrak")   # ide mentjük a könyv ábráit
os.makedirs(ABRA, exist_ok=True)
plt.rcParams.update({"figure.dpi": 110, "font.size": 10, "axes.grid": True})
np.set_printoptions(precision=4, suppress=True)

# %% [markdown]
# ## 3.1. példa – a részletes modell (M)
#
# Szakaszos, tökéletesen kevert, izoterm reaktor; híg folyadékfázis.
# $r_1 = k_1 c_\mathrm{B}$, $r_2 = k_2 c_\mathrm{C}$, $r_3 = k_3 c_\mathrm{B}$.

# %%
# <<reszletes>>
def merleg_reszletes(t, c, k):
    """A B<->C, B->D rendszer komponensmérlegei (részletes modell, M).
    c = [cB, cC, cD] mol/l,  k = [k1, k2, k3] 1/s."""
    k1, k2, k3 = k
    cB, cC, cD = c
    r1, r2, r3 = k1 * cB, k2 * cC, k3 * cB      # reakciósebességek
    return [-r1 + r2 - r3,                      # R_B
             r1 - r2,                           # R_C
             r3]                                # R_D

k = [0.01, 0.01, 0.02]          # 1/s  (a diasor alapesete)
c0 = [1.0, 0.0, 0.0]            # mol/l
t = np.linspace(0, 500, 501)    # s
sol = solve_ivp(merleg_reszletes, (0, 500), c0, args=(k,), t_eval=t,
                rtol=1e-9, atol=1e-12)
# <<reszletes_vege>>

# %% [markdown]
# A lineáris rendszer zárt alakban is megoldható: $\mathbf{c}(t)=e^{\mathbf{A}t}\mathbf{c}_0$.

# %%
# <<sajatertek>>
def rendszermatrix(k):
    k1, k2, k3 = k
    return np.array([[-(k1 + k3),  k2, 0.0],
                     [  k1,       -k2, 0.0],
                     [  k3,       0.0, 0.0]])

A = rendszermatrix(k)
lam = np.linalg.eigvals(A[:2, :2])          # cD nem hat vissza
print("sajátértékek [1/s]:", np.sort(lam.real))
for ti in [50, 100, 200, 500]:
    print(f"t = {ti:4d} s  c =", expm(A * ti) @ np.array(c0))
# <<sajatertek_vege>>
print("max. eltérés solve_ivp vs. expm:",
      np.max(np.abs(sol.y[:, 100] - expm(A * 100) @ np.array(c0))))

# %%
cB, cC, cD = sol.y
r = np.vstack([k[0] * cB, k[1] * cC, k[2] * cB])
R = np.array([merleg_reszletes(0, sol.y[:, i], k) for i in range(len(t))]).T
fig, ax = plt.subplots(3, 1, figsize=(6.2, 6.4), sharex=True)
for y, lab in zip(sol.y, ["$c_B$", "$c_C$", "$c_D$"]):
    ax[0].plot(t, y, label=lab)
for y, lab in zip(r, ["$r_1$", "$r_2$", "$r_3$"]):
    ax[1].plot(t, y, label=lab)
for y, lab in zip(R, ["$R_B$", "$R_C$", "$R_D$"]):
    ax[2].plot(t, y, label=lab)
ax[0].set_ylabel("koncentráció [mol/l]")
ax[1].set_ylabel("reakciósebesség\n[mol/(l s)]")
ax[2].set_ylabel("komponensforrás\n[mol/(l s)]")
ax[2].set_xlabel("idő [s]")
for a in ax:
    a.legend(loc="right")
fig.tight_layout()
fig.savefig(os.path.join(ABRA, "ch03_alapeset.pdf"))
plt.show()

# %% [markdown]
# ## 3.2. példa – explicit Euler-módszer merev rendszeren
#
# $k_1 = k_2 = 1\ \mathrm{s^{-1}}$, $k_3 = 0{,}01\ \mathrm{s^{-1}}$: a két időskála aránya kb. 400.

# %%
# <<euler>>
def explicit_euler(f, tveg, c0, dt, *args):
    """c_{i+1} = c_i + dt * f(t_i, c_i)"""
    n = int(round(tveg / dt))
    tt = np.linspace(0.0, n * dt, n + 1)
    C = np.zeros((n + 1, len(c0)))
    C[0] = c0
    for i in range(n):
        C[i + 1] = C[i] + dt * np.asarray(f(tt[i], C[i], *args))
    return tt, C

k_merev = [1.0, 1.0, 0.01]
lam_m = np.linalg.eigvals(rendszermatrix(k_merev)[:2, :2]).real
dt_max = 2.0 / np.max(np.abs(lam_m))
print("sajátértékek:", np.sort(lam_m), " merevségi arány:",
      np.max(np.abs(lam_m)) / np.min(np.abs(lam_m)), " dt_max =", dt_max)
for dt in [0.5, 0.9, 1.0, 1.1]:
    _, C = explicit_euler(merleg_reszletes, 20.0, c0, dt, k_merev)
    print(f"dt = {dt:3.1f} s  c(20 s) =", C[-1])
print("pontos:            c(20 s) =", expm(rendszermatrix(k_merev) * 20) @ np.array(c0))
# <<euler_vege>>

# %%
fig, ax = plt.subplots(figsize=(6.2, 3.0))
tp = np.linspace(0, 20, 400)
ax.plot(tp, [(expm(rendszermatrix(k_merev) * x) @ np.array(c0))[1] for x in tp],
        "k", lw=2, label="pontos megoldás")
for dt, st in [(0.5, "o-"), (0.9, "s-"), (1.1, "^-")]:
    tt, C = explicit_euler(merleg_reszletes, 20.0, c0, dt, k_merev)
    ax.plot(tt, C[:, 1], st, ms=3, lw=0.8, label=f"Euler, $\\Delta t$ = {dt} s")
ax.set_ylim(-1.0, 1.5)
ax.set_xlabel("idő [s]")
ax.set_ylabel("$c_C$ [mol/l]")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(ABRA, "ch03_euler.pdf"))
plt.show()

# %% [markdown]
# ## 3.3. példa – gyors (RM1) és lassú (RM2) redukált modell
#
# $k_1 = 0{,}04$, $k_2 = 0{,}05$, $k_3 = 0{,}0005\ \mathrm{s^{-1}}$ (saját választás, $k_1\approx k_2\gg k_3$).

# %%
# <<redukalt>>
def rm1_gyors(t, k, c0=1.0):
    """Gyors redukált modell: cD ~ 0, cB + cC = c0, B <-> C egyensúlyra áll."""
    k1, k2, _ = k
    cC = c0 * k1 / (k1 + k2) * (1.0 - np.exp(-(k1 + k2) * t))
    return np.array([c0 - cC, cC, np.zeros_like(cC)])

def rm2_lassu(t, k, c0=1.0):
    """Lassú redukált modell: cC = K cB (kvázi-egyensúly), csak a B -> D lép."""
    k1, k2, k3 = k
    keff = k3 * k2 / (k1 + k2)                 # látszólagos sebességi állandó
    s = c0 * np.exp(-keff * t)                 # s = cB + cC
    return np.array([s * k2 / (k1 + k2), s * k1 / (k1 + k2), c0 - s])

k_red = [0.04, 0.05, 0.0005]
keff = k_red[2] * k_red[1] / (k_red[0] + k_red[1])
print("eps = k3/k1 =", k_red[2] / k_red[0], "  K = k1/k2 =", k_red[0] / k_red[1])
print("keff =", keff, "1/s   felezési idő =", np.log(2) / keff, "s")
A_red = rendszermatrix(k_red)
print("a részletes modell sajátértékei:", np.sort(np.linalg.eigvals(A_red[:2, :2]).real))
for ti in [10, 50, 1000, 2000]:
    pontos = expm(A_red * ti) @ np.array(c0)
    print(f"t = {ti:5d} s  M: {pontos}  RM1: {rm1_gyors(ti, k_red)}  RM2: {rm2_lassu(ti, k_red)}")
# <<redukalt_vege>>

# %%
tl = np.logspace(-1, np.log10(2.0e4), 400)
M = np.array([expm(A_red * x) @ np.array(c0) for x in tl]).T
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.0), sharey=True)
for a, idx, nev in [(ax[0], 0, "$c_B$"), (ax[1], 2, "$c_D$")]:
    a.semilogx(tl, M[idx], "k", lw=2, label="részletes (M)")
    a.semilogx(tl, rm1_gyors(tl, k_red)[idx], "--", label="gyors (RM1)")
    a.semilogx(tl, rm2_lassu(tl, k_red)[idx], ":", lw=2, label="lassú (RM2)")
    a.set_xlabel("idő [s]")
    a.set_title(nev)
ax[0].set_ylabel("koncentráció [mol/l]")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(ABRA, "ch03_redukalt.pdf"))
plt.show()

# %% [markdown]
# ## 3.4. példa – enzimkatalizált reakció, Michaelis–Menten-közelítés
#
# $\mathrm{E}+\mathrm{S}\rightleftharpoons\mathrm{ES}\to\mathrm{E}+\mathrm{P}$,
# $c_\mathrm{E}^0 = 0{,}02$, $c_\mathrm{S}^0 = 1\ \mathrm{mol/l}$.

# %%
# <<enzim>>
def enzim_reszletes(t, y, p):
    """y = [cS, cES];  cE = cE0 - cES,  cP = cS0 - cS - cES."""
    k1, k2, k3, cE0 = p["k1"], p["k2"], p["k3"], p["cE0"]
    cS, cES = y
    r1 = k1 * cS * (cE0 - cES)
    return [-r1 + k2 * cES, r1 - (k2 + k3) * cES]

def michaelis_menten(t, y, p):
    """Lassú redukált modell (RM2): dcS/dt = -vmax cS / (KM + cS)."""
    KM = (p["k2"] + p["k3"]) / p["k1"]
    return [-p["k3"] * p["cE0"] * y[0] / (KM + y[0])]

esetek = {"A": dict(k1=100.0, k2=20.0, k3=10.0, cE0=0.02, cS0=1.0),
          "B": dict(k1=10.0, k2=80.0, k3=10.0, cE0=0.02, cS0=1.0)}
for nev, p in esetek.items():
    KM = (p["k2"] + p["k3"]) / p["k1"]
    vmax = p["k3"] * p["cE0"]
    tau_gyors = 1.0 / (p["k1"] * p["cS0"] + p["k2"] + p["k3"])
    eps_ss = p["cE0"] / (p["cS0"] + KM)        # Segel–Slemrod-kritérium
    print(f"{nev}: KM = {KM:.3g} mol/l, vmax = {vmax:.3g} mol/(l s), "
          f"tau_gyors = {tau_gyors:.3g} s, cE0/(cS0+KM) = {eps_ss:.3g}")
# <<enzim_vege>>

# %%
def megold_enzim(p, tveg):
    full = solve_ivp(enzim_reszletes, (0, tveg), [p["cS0"], 0.0], args=(p,),
                     method="Radau", rtol=1e-10, atol=1e-13, dense_output=True)
    mm = solve_ivp(michaelis_menten, (0, tveg), [p["cS0"]], args=(p,),
                   method="Radau", rtol=1e-10, atol=1e-13, dense_output=True)
    return full, mm

fig, ax = plt.subplots(2, 1, figsize=(6.2, 4.8), sharex=True)
for nev, p in esetek.items():
    full, mm = megold_enzim(p, 20.0)
    tp = np.linspace(0, 20, 801)
    KM = (p["k2"] + p["k3"]) / p["k1"]
    ax[0].plot(tp, full.sol(tp)[0], lw=2, label=f"{nev}: részletes")
    ax[0].plot(tp, mm.sol(tp)[0], "k:", lw=1.5)
    ax[1].plot(tp, full.sol(tp)[1], lw=2, label=f"{nev}: részletes")
    cs = mm.sol(tp)[0]
    ax[1].plot(tp, p["cE0"] * cs / (KM + cs), "k:", lw=1.5)
ax[0].plot([], [], "k:", label="Michaelis–Menten (RM2)")
ax[0].set_ylabel("$c_S$ [mol/l]")
ax[1].set_ylabel("$c_{ES}$ [mol/l]")
ax[1].set_xlabel("idő [s]")
ax[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(ABRA, "ch03_enzim.pdf"))
plt.show()

# %% [markdown]
# ## A fejezet feladatainak ellenőrző számításai

# %%
# 3.1. feladat: alapeset, t = 100 s
c100 = expm(rendszermatrix(k) * 100) @ np.array(c0)
print("3.1:", c100, " összeg:", c100.sum())

# 3.2. feladat: dt_max a merev esetre
print("3.2: dt_max =", dt_max)

# 3.3. feladat: cD(1000 s) részletes és lassú modellel, relatív hiba
pM = (expm(A_red * 1000) @ np.array(c0))[2]
pR = rm2_lassu(1000.0, k_red)[2]
print(f"3.3: cD_M = {pM:.4f}, cD_RM2 = {pR:.4f}, rel. hiba = {(pR - pM) / pM * 100:.2f} %")

# 3.4. feladat: 90%-os konverzió ideje (A eset)
p = esetek["A"]
KM, vmax = (p["k2"] + p["k3"]) / p["k1"], p["k3"] * p["cE0"]
X = 0.9
t90_mm = (KM * np.log(1 / (1 - X)) + p["cS0"] * X) / vmax
full, _ = megold_enzim(p, 20.0)
t90_M = brentq(lambda x: full.sol(x)[0] - (1 - X) * p["cS0"], 0.1, 20.0)
print(f"3.4: t90 (MM, zárt alak) = {t90_mm:.3f} s,  t90 (részletes) = {t90_M:.3f} s")

# 3.5. feladat: a kvázistacionárius közelítés érvényessége két enzimkoncentrációnál
for cE0 in [0.02, 0.5]:
    pp = dict(esetek["A"], cE0=cE0)
    KM, vmax = (pp["k2"] + pp["k3"]) / pp["k1"], pp["k3"] * cE0
    t50 = (KM * np.log(2) + 0.5 * pp["cS0"]) / vmax       # MM szerint cS = 0,5
    full, _ = megold_enzim(pp, t50)
    cS, cES = full.sol(t50)
    print(f"3.5: cE0 = {cE0}: cE0/(cS0+KM) = {cE0 / (pp['cS0'] + KM):.4f}, "
          f"t50_MM = {t50:.4f} s, részletes: cS = {cS:.4f}, cES = {cES:.4f}, "
          f"cP = {pp['cS0'] - cS - cES:.4f}")
