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
    a = 1.5e5 / (100 * 239)
    for _ in range(nlep):
        k = 7.2e10 * np.exp(-8750 / T)
        CA = (CA + dt * F / 100 * CAf) / (1 + dt * (F / 100 + k))
        T = (T + dt * (F / 100 * Tf + a * Tc + 5e4 / 239 * k * CA)) / (1 + dt * (F / 100 + a))
    return CA, T

HATAR = np.array([-3, -1.5, -0.5, 0.5, 1.5, 3]); AKC = np.array([-4, -2, 0, 2, 4]); TSP = 344.1

def szabalyozas_epizod(Q, modszer, par, s):
    CA, T = 0.606, TSP; u, s = pm_egyenletes(4, s); Tf = 350 + 30 * (u - 0.5)
    Tt, Tct = np.zeros(100), np.zeros(100); x = int(np.sum(T - TSP > HATAR))
    for k in range(100):
        if modszer == "nincs": Tc = 330.0
        elif modszer == "P": Tc = min(max(330 - par * (T - TSP), 324), 336)
        else:
            a = int(np.argmax(Q[x]))
            if modszer == "tanul":
                v, s = pm_egyenletes(2, s)
                if v[0] < par[2]: a = min(int(np.floor(v[1] * 5)), 4)
            Tc = 330 + AKC[a]
        CA, T = cstr_dinamika(CA, T, 100, 1, Tf[k // 25], Tc, 0.05, 10)
        r = -(T - TSP) ** 2; xu = int(np.sum(T - TSP > HATAR))
        if modszer == "tanul": Q[x, a] += par[0] * (r + par[1] * Q[xu].max() - Q[x, a])
        x = xu; Tt[k], Tct[k] = T, Tc
    return np.mean((Tt - TSP) ** 2), Tt, Tct, Q, s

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
# ## 10.2. példa – Q-tanulás a CSTR hőmérséklet-szabályozására

# %%
Q = np.zeros((7, 5)); s = 99; Jtan = np.zeros(300)
for ep in range(300): Jtan[ep], _, _, Q, s = szabalyozas_epizod(Q, "tanul", [0.1, 0.9, 0.1], s)
pol = Q.argmax(1)
print(f"tanítás: átlagos J az első 20 epizódban {Jtan[:20].mean():.3f}, az utolsó 20-ban {Jtan[-20:].mean():.3f}")
print("megtanult stratégia (T - Tsp sáv -> Tc - 330 K):")
for nv, p in zip(["< -3", "-3..-1,5", "-1,5..-0,5", "-0,5..0,5", "0,5..1,5", "1,5..3", "> 3"], pol): print(f"  {nv:11s} {AKC[p]:+3d}")
for m, nv in [("nincs", "nincs szabályozás"), ("P", "P-szabályozó (Kp = 0,5)"), ("moho", "Q-tanulás (mohó)")]:
    st = 5000; Js = []
    for ep in range(20): j, _, _, _, st = szabalyozas_epizod(Q, m, 0.5, st); Js.append(j)
    print(f"{nv:26s} átlagos négyzetes eltérés {np.mean(Js):.3f} K^2")
plt.plot(Jtan, ".", color="0.6"); plt.plot(np.arange(10.5, 291), np.convolve(Jtan, np.ones(20) / 20, "valid")); plt.ylim(0, 15); plt.show()

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
r = np.array([-1, -1, -1, 10.]); G = lambda g: np.sum(g ** np.arange(4) * r)
print(f"10.1: G (gamma = 1) = {G(1.0):g}, G (gamma = 0.9) = {G(0.9):.3f}, G (gamma = 0.5) = {G(0.5):.3f}")
print(f"10.2: V2(1,2) = {Vk[1,0,1]:.4f}, V2(1,3) = {Vk[1,0,2]:.4f}, V3(1,2) = {Vk[2,0,1]:.4f}, V3(1,3) = {Vk[2,0,2]:.4f}")
print(f"10.3: epszilon = 0.1, 5 akció: a mohó akció valószínűsége {1-0.1+0.1/5:.3f}, egy adott másiké {0.1/5:.3f}")
print(f"10.4: Q-frissítés: Q = 0 + 0.5*(-1 + 0.9*(-2) - 0) = {0.5*(-1+0.9*(-2)):.2f}")
print(f"10.5: diszkontált végtelen sor: -1/(1 - gamma), gamma = 0.9: {-1/(1-0.9):.1f}; gamma = 0.99: {-1/(1-0.99):.1f}")
