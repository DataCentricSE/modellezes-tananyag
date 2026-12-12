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
# # II. kötet, 10. fejezet – Megerősítéses tanulás
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch10/fejezet10_peldak.m`) Python-változata.* A rácsvilág dinamikus
# programozása és a CSTR hőmérséklet-szabályozásának Q-tanulása saját kód; a Gymnasium / Stable-Baselines3 könyvtárak
# ugyanezt általános környezetekre adják.

# %%
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110})

def pm_egyenletes(n, s):
    u = np.empty(n)
    for i in range(n): s = (16807 * s) % 2147483647; u[i] = s / 2147483647
    return u, s

def racsvilag(modszer, kmax, gamma=1.0):
    V = np.zeros((4, 4)); cel = np.zeros((4, 4), bool); cel[0, 0] = cel[3, 3] = True
    lep = [(-1, 0), (1, 0), (0, -1), (0, 1)]; Vk = np.zeros((3, 4, 4))
    for k in range(kmax):
        Vu = np.zeros((4, 4))
        for i in range(4):
            for j in range(4):
                if cel[i, j]: continue
                q = [-1 + gamma * V[min(max(i + di, 0), 3), min(max(j + dj, 0), 3)] for di, dj in lep]
                Vu[i, j] = np.mean(q) if modszer == "ertekeles" else max(q)
        V = Vu
        if k < 3: Vk[k] = V
    return V, Vk

def cstr_dinamika(CA, T, F, CAf, Tf, Tc, dt, nlep):
    """Másodrendű prediktor–korrektor: félimplicit Euler-prediktor, trapéz korrektor."""
    a = 1.5e5 / (100 * 239); b = 5e4 / 239; q = F / 100
    for _ in range(nlep):
        k0 = 7.2e10 * np.exp(-8750 / T)
        CAp = (CA + dt * q * CAf) / (1 + dt * (q + k0))
        Tp = (T + dt * (q * Tf + a * Tc + b * k0 * CAp)) / (1 + dt * (q + a))
        r = 0.5 * (k0 * CA + 7.2e10 * np.exp(-8750 / Tp) * CAp)
        CA = max((CA + dt * (q * CAf - 0.5 * q * CA - r)) / (1 + 0.5 * dt * q), 0.0)
        T = (T + dt * (q * Tf + a * Tc + b * r - 0.5 * (q + a) * T)) / (1 + 0.5 * dt * (q + a))
    return CA, T

ALAP = dict(hatar=np.array([-3, -1.5, -0.5, 0.5, 1.5, 3]), zhatar=np.array([]), akc=np.array([-4, -2, 0, 2, 4])); TSP = 344.1

def szabalyozas_epizod(Q, modszer, par, s, beall=ALAP):
    hatar, zh, akc = beall["hatar"], beall["zhatar"], beall["akc"]; na, nd = len(akc), len(zh) + 1
    CA, T = 0.606, TSP; u, s = pm_egyenletes(4, s); Tf = 350 + 30 * (u - 0.5); I = 0.0
    Tt, Tct = np.zeros(100), np.zeros(100)
    allapot = lambda T, tf: int(np.sum(T - TSP > hatar)) * nd + int(np.sum(tf - 350 > zh))
    x = allapot(T, Tf[0])
    for k in range(100):
        if modszer == "nincs": Tc = 330.0
        elif modszer == "P": Tc = min(max(330 - par * (T - TSP), 324), 336)
        elif modszer == "PI":
            e = T - TSP; I += par[1] * e; Tc = 330 - par[0] * e - I
            if Tc < 324 or Tc > 336: I -= par[1] * e; Tc = min(max(Tc, 324), 336)
        else:
            a = int(np.argmax(Q[x]))
            if modszer == "tanul":
                v, s = pm_egyenletes(2, s)
                if v[0] < par[2]: a = min(int(np.floor(v[1] * na)), na - 1)
            Tc = 330 + akc[a]
        CA, T = cstr_dinamika(CA, T, 100, 1, Tf[k // 25], Tc, 0.025, 20)
        r = -(T - TSP) ** 2; xu = allapot(T, Tf[min(k + 1, 99) // 25])
        if modszer == "tanul": Q[x, a] += par[0] * (r + par[1] * Q[xu].max() - Q[x, a])
        x = xu; Tt[k], Tct[k] = T, Tc
    return np.mean((Tt - TSP) ** 2), Tt, Tct, Q, s

def katalizator_mdp(gamma, kmax, strategia=None):
    akt = [1, 0.8, 0.55, 0.3]; p = 0.3; V = np.zeros(4); Qsa = np.zeros((4, 2))
    for _ in range(kmax):
        for st in range(4):
            Qsa[st, 0] = 10 * akt[st] + gamma * ((1 - p) * V[st] + p * V[min(st + 1, 3)]); Qsa[st, 1] = -12 + gamma * V[0]
        V = Qsa.max(1) if strategia is None else Qsa[np.arange(4), np.array(strategia) - 1]
    return V, Qsa.argmax(1), Qsa

# %% [markdown]
# ## 10.1. példa – dinamikus programozás a rácsvilágon

# %%
V, Vk = racsvilag("ertekeles", 1000)
for k in range(3): print(f"véletlen stratégia, V{k+1}: " + "".join(f"{v:6.2f}" for v in Vk[k].ravel()))
print("véletlen stratégia, konvergált V:")
for row in V: print("  " + "".join(f"{v:6.1f}" for v in row))
Vo, _ = racsvilag("ertekiteracio", 10); print("értékiteráció, optimális V:")
for row in Vo: print("  " + "".join(f"{v:6.1f}" for v in row))

# %% [markdown]
# ## 10.2. példa – katalizátorregenerálás ütemezése értékiterációval

# %%
Vk2, polk, Qk = katalizator_mdp(0.95, 500)
print("állapot      Q(üzemel)  Q(regenerál)   V*      döntés")
for i, nv in enumerate(["friss", "enyhén", "erősen", "kimerült"]):
    print(f"{nv:10s} {Qk[i, 0]:10.2f} {Qk[i, 1]:12.2f} {Vk2[i]:8.2f}   {['üzemel', 'regenerál'][polk[i]]}")
Vs = katalizator_mdp(0.95, 500, [1, 1, 1, 1])[0]; Vu = katalizator_mdp(0.95, 500, [1, 1, 1, 2])[0]; Vg = katalizator_mdp(0.95, 500, [1, 2, 2, 2])[0]
print(f"V(friss): soha nem regenerál {Vs[0]:.2f}; csak kimerülten {Vu[0]:.2f}; már enyhe romlásnál {Vg[0]:.2f}; optimális {Vk2[0]:.2f}")

# %% [markdown]
# ## 10.3. példa – Q-tanulás a CSTR hőmérséklet-szabályozására

# %%
AKC = ALAP["akc"]; Q = np.zeros((7, 5)); s = 99; Jtan = np.zeros(300)
for ep in range(300): Jtan[ep], _, _, Q, s = szabalyozas_epizod(Q, "tanul", [0.1, 0.9, 0.1], s)
pol = Q.argmax(1)
print(f"(a) tanítás: átlagos J az első 20 epizódban {Jtan[:20].mean():.3f}, az utolsó 20-ban {Jtan[-20:].mean():.3f}")
print("megtanult stratégia (T - Tsp sáv -> Tc - 330 K): " + "".join(f"{AKC[p]:+d} " for p in pol))
bov = dict(hatar=ALAP["hatar"], zhatar=np.arange(-12, 13, 3), akc=np.arange(-6, 6.1, 0.5))
Q2 = np.zeros((70, 25)); s = 99; nep = 2000; Jtan2 = np.zeros(nep)
for ep in range(nep):
    epsz = max(0.02, 0.3 * (1 - ep / (0.8 * nep)))
    Jtan2[ep], _, _, Q2, s = szabalyozas_epizod(Q2, "tanul", [0.1, 0.9, epsz], s, bov)
P2 = bov["akc"][Q2.argmax(1)].reshape(7, 10)
print(f"(b) tanítás: átlagos J az első 20 epizódban {Jtan2[:20].mean():.3f}, az utolsó 20-ban {Jtan2[-20:].mean():.3f}")
print("(b) stratégia a -0,5..0,5 K hibasávban, Tf-sávonként (Tc - 330 K): " + "".join(f"{v:+.1f} " for v in P2[3]))
Kpr, Kir = [0, 0.1, 0.2, 0.3], [0.2, 0.3, 0.4, 0.5]; Jh = np.zeros((4, 4))      # PI-hangolás külön zavarássorozaton
for i in range(4):
    for j in range(4):
        st = 777
        for ep in range(20): je, _, _, _, st = szabalyozas_epizod(None, "PI", [Kpr[i], Kir[j]], st); Jh[i, j] += je / 20
i, j = np.unravel_index(np.argmin(Jh.T), (4, 4))[::-1]; Kpi = [Kpr[i], Kir[j]]             # MATLAB-sorrend (oszlopfolytonos)
print(f"PI-hangolás (rácskeresés, külön zavarások): Kp = {Kpi[0]:.1f}, Ki = {Kpi[1]:.1f}")
esetek = [("nincs", 0, "nincs szabályozás"), ("P", 0.5, "P-szabályozó (Kp = 0,5)"), ("PI", Kpi, "PI-szabályozó (hangolt)"),
          ("moho", 0, "Q-tanulás (a): 7 állapot, 5 akció"), ("moho", 0, "Q-tanulás (b): 70 állapot, 25 akció")]
for i, (m, par, nv) in enumerate(esetek):
    st = 5000; Js = []
    for ep in range(20):
        j, _, _, _, st = szabalyozas_epizod(Q2, m, par, st, bov) if i == 4 else szabalyozas_epizod(Q, m, par, st)
        Js.append(j)
    print(f"{nv:36s} átlagos négyzetes eltérés {np.mean(Js):.3f} K^2")
plt.plot(np.arange(10.5, 291), np.convolve(Jtan, np.ones(20) / 20, "valid"), label="(a) alap")
plt.plot(np.arange(10.5, nep - 9), np.convolve(Jtan2, np.ones(20) / 20, "valid"), label="(b) bővített"); plt.ylim(0, 15); plt.legend(); plt.show()
plt.imshow(P2, aspect="auto"); plt.colorbar(label="Tc - 330 K"); plt.xlabel("Tf-sáv"); plt.ylabel("T - Tsp sáv"); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
r = np.array([-1, -1, -1, 10.]); G = lambda g: np.sum(g ** np.arange(4) * r)
print(f"10.1: G (gamma = 1) = {G(1.0):g}, G (gamma = 0.9) = {G(0.9):.3f}, G (gamma = 0.5) = {G(0.5):.3f}")
print(f"10.2: V2(1,2) = {Vk[1,0,1]:.4f}, V2(1,3) = {Vk[1,0,2]:.4f}, V3(1,2) = {Vk[2,0,1]:.4f}, V3(1,3) = {Vk[2,0,2]:.4f}")
print(f"10.3: epszilon = 0.1, 5 akció: a mohó akció valószínűsége {1-0.1+0.1/5:.3f}, egy adott másiké {0.1/5:.3f}")
print(f"10.4: Q-frissítés: Q = 0 + 0.5*(-1 + 0.9*(-2) - 0) = {0.5*(-1+0.9*(-2)):.2f}")
print(f"10.5: diszkontált végtelen sor: -1/(1 - gamma), gamma = 0.9: {-1/(1-0.9):.1f}; gamma = 0.99: {-1/(1-0.99):.1f}")
