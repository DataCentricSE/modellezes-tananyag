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
# # II. kötet, 2. fejezet – Feltáró adatelemzés (EDA)
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch02/fejezet02_peldak.m`) Python-változata.*
# A kvantiliseket a MATLAB `prctile` definíciójával (`method="hazen"`, p = (i - 0,5)/n) számítjuk.

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"figure.dpi": 110})
adat = "../../adatok/"

def leiro_stat(X, nevek):
    X = np.asarray(X, float); m, s = X.mean(0), X.std(0, ddof=1)
    q = np.percentile(X, [25, 50, 75], axis=0, method="hazen")
    return pd.DataFrame({"atlag": m, "median": np.median(X, 0), "szoras": s, "CV_szazalek": 100 * s / m,
                         "ferdeseg": stats.skew(X, axis=0), "min": X.min(0), "Q1": q[0], "Q3": q[2], "max": X.max(0)}, index=nevek)

# %% [markdown]
# ## 2.1. példa – leíró statisztika

# %%
D = pd.read_csv(adat + "distillation-tower.csv")
print(f"{len(D)} minta, {D.shape[1]-1} változó (+ dátum)")
valt = ["Temp1", "FlowC1", "PressureC1", "OC1", "FlowC3", "VapourPressure"]
T = leiro_stat(D[valt], valt)
print(f"{'változó':15s} {'átlag':>7s} {'medián':>7s} {'szórás':>6s} {'CV%':>5s} {'ferd.':>6s} {'min':>7s} {'Q1':>7s} {'Q3':>7s} {'max':>7s}")
for v, r in T.iterrows():
    print(f"{v:15s} {r.iloc[0]:7.2f} {r.iloc[1]:7.2f} {r.iloc[2]:6.2f} {r.iloc[3]:5.1f} {r.iloc[4]:6.2f} {r.iloc[5]:7.2f} {r.iloc[6]:7.2f} {r.iloc[7]:7.2f} {r.iloc[8]:7.2f}")

# %% [markdown]
# ## 2.2. példa – kívülállók és ábrák

# %%
y = D["VapourPressure"].to_numpy(); IQR = T.loc["VapourPressure", "Q3"] - T.loc["VapourPressure", "Q1"]
ah, fh = T.loc["VapourPressure", "Q1"] - 1.5 * IQR, T.loc["VapourPressure", "Q3"] + 1.5 * IQR; ki = (y < ah) | (y > fh)
print(f"VapourPressure: IQR = {IQR:.2f}, határok [{ah:.2f}, {fh:.2f}]\n  kívülálló: {ki.sum()} minta ({' '.join(f'{v:.1f}' for v in np.sort(y[ki])[::-1])})")
Xall = D.iloc[:, 1:].to_numpy(); nk = 0
for j in range(Xall.shape[1]):
    q1, q3 = np.percentile(Xall[:, j], [25, 75], method="hazen"); I = q3 - q1
    nk += np.any((Xall[:, j] < q1 - 1.5 * I) | (Xall[:, j] > q3 + 1.5 * I))
print(f"legalább egy kívülállót tartalmazó változók: {nk} / {Xall.shape[1]}")
fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
ax[0].hist(y, 20); ax[1].boxplot(y); n = len(y); zq = stats.norm.ppf((np.arange(1, n + 1) - 0.5) / n)
ax[2].plot(zq, np.sort(y), "o", ms=3); ax[2].plot(zq, y.mean() + y.std(ddof=1) * zq, "r-"); plt.show()

# %% [markdown]
# ## 2.3. példa – korreláció

# %%
nevek = list(D.columns[1:]); R = np.corrcoef(Xall, rowvar=False); r = R[:-1, -1]; idx = np.argsort(-np.abs(r), kind="stable")
print("a VapourPressure-rel legerősebben korreláló változók:")
for i in idx[:6]: print(f"  {nevek[i]:13s} r = {r[i]:+.3f}")
Rb = R[:-1, :-1] - np.eye(len(nevek) - 1); a, b = sorted(np.unravel_index(np.argmax(np.abs(Rb), axis=None), Rb.shape))
print(f"legerősebb korreláció két bemenet között: {nevek[a]} -- {nevek[b]}, r = {Rb[a, b]:+.4f}")
print(f"|r| > 0.9 bemenetpárok száma: {int((np.abs(Rb) > 0.9).sum() / 2)}")
plt.imshow(R, vmin=-1, vmax=1); plt.colorbar(); plt.xticks(range(len(nevek)), nevek, rotation=90, fontsize=6); plt.yticks(range(len(nevek)), nevek, fontsize=6); plt.show()
pd.plotting.scatter_matrix(D[[nevek[i] for i in idx[:3]] + ["VapourPressure"]], figsize=(8, 8), s=5); plt.show()

# %% [markdown]
# ## 2.4. példa – debutanizer

# %%
B = pd.read_csv(adat + "debutanizer.csv").to_numpy()
print(f"debutanizer: {B.shape[0]} minta, {B.shape[1]} változó")
rb = np.corrcoef(B, rowvar=False); print("korreláció y-nal: " + " ".join(f"{v:+.3f}" for v in rb[:7, 7]))
yb = B[:, 7] - B[:, 7].mean(); lag = [1, 5, 10, 20, 50, 100]
ac = [np.sum(yb[:-k] * yb[k:]) / np.sum(yb**2) for k in lag]
print(f"y autokorrelációja, k = [{' '.join(map(str, lag))}]: " + " ".join(f"{v:.3f}" for v in ac))

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
x = np.array([10, 12, 14, 15, 17, 18, 18, 24])
print(f"2.1: átlag {x.mean():.2f}, szórás (n-1) {x.std(ddof=1):.4f}, (n) {x.std():.4f}, medián {np.median(x):.1f}, módusz {stats.mode(x).mode}")
Tb = leiro_stat(B, ["u1", "u2", "u3", "u4", "u5", "u6", "u7", "y"])
print("2.2: debutanizer y: átlag {:.4f}, medián {:.4f}, ferdeség {:.3f}, Q1 {:.4f}, Q3 {:.4f}".format(*Tb.loc["y", ["atlag", "median", "ferdeseg", "Q1", "Q3"]]))
fh2 = Tb.loc["y", "Q3"] + 1.5 * (Tb.loc["y", "Q3"] - Tb.loc["y", "Q1"])
print("     felső határ (Q3 + 1,5 IQR) {:.4f}, fölötte {:d} minta".format(fh2, int((B[:, 7] > fh2).sum())))
j = int(np.argmax(np.abs(R[-1, :-1])))
print(f"2.3: legerősebben korreláló bemenet: {nevek[j]}; ennek CV-je: {100*Xall[:, j].std(ddof=1)/Xall[:, j].mean():.2f} %")
pe = lambda a, b: np.corrcoef(D[a], D[b])[0, 1]; sp = lambda a, b: stats.spearmanr(D[a], D[b])[0]
print(f"2.4: VapourPressure -- InvTemp3: Pearson {pe('VapourPressure','InvTemp3'):.4f}, Spearman {sp('VapourPressure','InvTemp3'):.4f}\n"
      f"     VapourPressure -- OC1:      Pearson {pe('VapourPressure','OC1'):.4f}, Spearman {sp('VapourPressure','OC1'):.4f}")
q = D.FlowC1.to_numpy()[1:] / D.FlowC1.to_numpy()[:-1]
print(f"2.5: FlowC1 egymást követő arányai: számtani átlag {q.mean():.5f}, mértani közép {np.exp(np.log(q).mean()):.5f}")
