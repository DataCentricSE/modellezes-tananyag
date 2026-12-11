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
# # II. kötet, 3. fejezet – Hiányzó adatok és adatelőkészítés
#
# *A könyvben közölt MATLAB-kód (`matlab/k2/ch03/fejezet03_peldak.m`) Python-változata.*

# %%
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
plt.rcParams.update({"figure.dpi": 110})
B = pd.read_csv("../../adatok/debutanizer.csv").to_numpy(); y, u3 = B[:, 7], B[:, 2]; n = len(y)

def vdc(n, b):
    u = np.zeros(n)
    for i in range(1, n + 1):
        f, r, k = 1.0, 0.0, i
        while k > 0: f /= b; r += f * (k % b); k //= b
        u[i - 1] = r
    return u
p80 = lambda x: np.interp(0.8, (np.arange(1, n + 1) - 0.5) / n, np.sort(x))

# %% [markdown]
# ## 3.1. példa – hiányzási mechanizmusok

# %%
r = vdc(n, 7)
hi = {"MCAR": r < 0.2, "MAR": u3 > p80(u3), "MNAR": y > p80(y)}
print(f"valódi átlag: {y.mean():.4f}, szórás: {y.std(ddof=1):.4f}")
for m, h in hi.items():
    print(f"{m:5s} {h.sum():4d} hiányzó ({100*h.mean():.1f} %); a megmaradtak átlaga {y[~h].mean():.4f} ({100*(y[~h].mean()/y.mean()-1):+.1f} %), szórása {y[~h].std(ddof=1):.4f}")

# %% [markdown]
# ## 3.2. példa – pótlási módszerek

# %%
h = hi["MCAR"]; ym = pd.Series(np.where(h, np.nan, y)); X = np.column_stack([np.ones(n), B[:, :7]])
b = np.linalg.lstsq(X[~h], y[~h], rcond=None)[0]
P = {"atlag": ym.fillna(ym.mean()), "median": ym.fillna(ym.median()), "LOCF": ym.ffill().bfill(),
     "linearis": pd.Series(interp1d(np.flatnonzero(~h), y[~h], fill_value="extrapolate")(np.arange(n))),  # végein extrapolál (fillmissing)
     "regresszio": ym.where(~h, X @ b)}
print(f"{'módszer':11s} {'RMSE':>9s} {'szórás':>9s} {'sd-arány':>9s}")
for m, yi in P.items():
    yi = yi.to_numpy(); print(f"{m:11s} {np.sqrt(np.mean((yi[h]-y[h])**2)):9.5f} {yi.std(ddof=1):9.5f} {yi.std(ddof=1)/y.std(ddof=1):9.3f}")
i0 = np.arange(1000, 1150); hm = h[i0]
plt.figure(figsize=(10, 4)); plt.plot(i0 + 1, y[i0], "k")
for k, mk in [("atlag", "bs"), ("linearis", "ro"), ("regresszio", "g^")]: plt.plot(i0[hm] + 1, P[k].to_numpy()[i0][hm], mk, ms=4)
plt.show()

# %% [markdown]
# ## 3.3. példa – skálázás és késleltetett jellemzők

# %%
z = (B - B.mean(0)) / B.std(0, ddof=1); mm = (B - B.min(0)) / (B.max(0) - B.min(0))
print(f"z-pontszám: átlagok max |.| = {np.abs(z.mean(0)).max():.1e}, szórások: " + " ".join(f"{v:.2f}" for v in z.std(0, ddof=1)))
print(f"min-max: tartomány [{mm.min():.2f}, {mm.max():.2f}]")
lag = list(range(0, 21, 2)); c5 = [np.corrcoef(B[:n-k, 4], y[k:])[0, 1] for k in lag]
print("y(t) és u5(t - k) korrelációja:\n  k = " + "".join(f"{v:6d} " for v in lag) + "\n  r = " + "".join(f"{v:+6.3f} " for v in c5))

# %% [markdown]
# ## A feladatok ellenőrző számításai

# %%
print(f"3.1: u3 átlaga ahol y hiányzik / megvan: MAR {u3[hi['MAR']].mean():.4f} / {u3[~hi['MAR']].mean():.4f}, MCAR {u3[hi['MCAR']].mean():.4f} / {u3[~hi['MCAR']].mean():.4f}")
print(f"3.2: teljes sorok aránya {0.95**8:.4f}")
no = (~h).sum(); print(f"3.3: {np.sqrt((no-1)/(n-1))*y[~h].std(ddof=1)/y.std(ddof=1):.4f}")
hb = np.zeros(n, bool); hb[1200:1250] = True; yb = pd.Series(np.where(hb, np.nan, y))
yl, yp = yb.interpolate(), yb.ffill().bfill(); yr = X[hb] @ np.linalg.lstsq(X[~hb], y[~hb], rcond=None)[0]
rm = lambda a: np.sqrt(np.mean((a - y[hb])**2))
print(f"3.4: 50 mintás blokk: RMSE lineáris {rm(yl.to_numpy()[hb]):.4f}, LOCF {rm(yp.to_numpy()[hb]):.4f}, regresszió {rm(yr):.4f}")
print("3.5: eredeti tartományok:\n     min " + "".join(f"{v:.2f} " for v in B.min(0)) + "\n     max " + "".join(f"{v:.2f} " for v in B.max(0)))
