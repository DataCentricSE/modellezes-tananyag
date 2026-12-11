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
# # 9. fejezet – Diszperz rendszerek: Monte-Carlo szimuláció
#
# *A könyvben közölt MATLAB-kód (`matlab/ch09/fejezet09_peldak.m`) Python-változata.*
# A Monte-Carlo eredmények a véletlenszám-generátor miatt eltérhetnek a könyvtől (statisztikusan azonosak).

# %%
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def halton(n, bazisok):
    H = np.zeros((n, len(bazisok)))
    for j, b in enumerate(bazisok):
        for i in range(1, n + 1):
            f, r, k = 1.0, 0.0, i
            while k > 0:
                f /= b; r += f * (k % b); k //= b
            H[i - 1, j] = r
    return H

# %% [markdown]
# ## 9.1. példa – pi becslése

# %%
rng = np.random.default_rng(2026)
Nl = np.round(np.logspace(2, 5, 7)).astype(int)
P = rng.random((Nl.max(), 2)); H = halton(Nl.max(), [2, 3])
for n in Nl:
    pP = 4 * np.mean((P[:n] ** 2).sum(1) <= 1); pH = 4 * np.mean((H[:n] ** 2).sum(1) <= 1)
    print(f"N = {n:6d}: álvéletlen {pP:.5f} (hiba {abs(pP - np.pi):.1e}), Halton {pH:.5f} (hiba {abs(pH - np.pi):.1e})")

# %% [markdown]
# ## 9.2. példa – jelzőanyag elkeveredése

# %%
def jelzoanyag_mc(c, g, teljes, mentes, rng):
    c = c.copy(); N = c.size; cv = []; ms = set(mentes)
    for e in range(1, g + 1):
        i, j = rng.choice(N, 2, replace=False)
        om = 1.0 if teljes else rng.random()
        cm = (c[i] + c[j]) / 2; c[i] += om * (cm - c[i]); c[j] += om * (cm - c[j])
        if e in ms: cv.append(c.std(ddof=1) / c.mean())
    return c, np.array(cv)

N, M = 1000, 100
c0 = np.zeros(N); c0[:M] = 1
mentes = [1] + list(range(1000, 20001, 1000))
rng = np.random.default_rng(2026)
_, cv1 = jelzoanyag_mc(c0, 20000, True, mentes, rng)
_, cv2 = jelzoanyag_mc(c0, 20000, False, mentes, rng)
cv0 = c0.std(ddof=1) / c0.mean(); g = np.array(mentes)
e1 = cv0 * (1 - 1 / (N - 1)) ** (g / 2); e2 = cv0 * (1 - (2 / 3) / (N - 1)) ** (g / 2)
for gg in (5000, 10000, 20000):
    k = mentes.index(gg); print(f"g = {gg}: teljes {cv1[k]:.4f} ({e1[k]:.4f}); véletlen {cv2[k]:.4f} ({e2[k]:.4f})")
plt.semilogy(g, cv1, "o", g, e1, "-", g, cv2, "s", g, e2, "-"); plt.xlabel("g"); plt.show()

# %% [markdown]
# ## 9.3. példa – A + B -> C ütköző elemekben

# %%
def reakcio_mc(N=1000, nu=0, dt=0.01, tmax=5, omegaC=1.0, rng=None):
    c = np.zeros((N, 3)); c[:N // 2, 0] = 1; c[N // 2:, 1] = 1
    ns = round(tmax / dt); cC = np.zeros(ns + 1); tar = 0.0
    for s in range(ns):
        tar += nu * N * dt / 2; npar = min(int(tar), N // 2); tar -= npar
        if npar:
            q = rng.choice(N, 2 * npar, replace=False); i1, i2 = q[:npar], q[npar:]
            om = rng.random((npar, 1)) * np.array([1, 1, omegaC])
            cm = (c[i1] + c[i2]) / 2; c[i1] += om * (cm - c[i1]); c[i2] += om * (cm - c[i2])
        a, b = c[:, 0].copy(), c[:, 1]; d = a - b; an = a / (1 + a * dt)
        j = np.abs(d) > 1e-12; an[j] = d[j] * a[j] / (a[j] - b[j] * np.exp(-d[j] * dt))
        c[:, 2] += a - an; c[:, 0] = an; c[:, 1] = an - d; cC[s + 1] = c[:, 2].mean()
    return cC, c

rng = np.random.default_rng(2026)
for nu in (0, 1, 10, 100):
    cC, _ = reakcio_mc(nu=nu, rng=rng); print(f"nu = {nu:3d}: <cC> = {cC[-1]:.4f}")
print(f"homogén: {0.5 - 0.5 / (1 + 0.5 * 5):.4f}")

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
p = np.pi / 4; print(f"9.1: N = {(1.96 * 4 * np.sqrt(p * (1 - p)) / 0.0005) ** 2:.3g}")
for a in (1, 2 / 3): print(f"9.2: a = {a:.3f}: g = {2 * np.log(0.01) / np.log(1 - a / (N - 1)):.0f}")
for Mi in (10, 100, 500):
    cc = np.zeros(N); cc[:Mi] = 100 / Mi
    _, cvm = jelzoanyag_mc(cc, 10000, False, [10000], np.random.default_rng(2026))
    print(f"9.3: M = {Mi}: CV0 = {cc.std(ddof=1) / cc.mean():.3f}, CV = {cvm[0]:.4f}")
print("9.4:", halton(5, [2, 3]).round(4).tolist())
for om in (1.0, 0.2):
    cC, c = reakcio_mc(nu=2, omegaC=om, rng=np.random.default_rng(2026))
    print(f"9.5: omegaC = {om}: <cC> = {cC[-1]:.4f}, CV(cC) = {c[:, 2].std(ddof=1) / c[:, 2].mean():.3f}")
