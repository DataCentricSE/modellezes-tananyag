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
# # 3. fejezet – Feladatok: részletes és redukált modellek
#
# A feladatok a könyv 3.8. szakaszában találhatók, megoldással együtt.
# Először önállóan próbálja megoldani őket; a `TODO` jelölésű helyeket kell kitölteni.
# Az eredményeket a könyv *Eredmény* lépésével, ill. a `03_redukalt_modellek.ipynb`
# notebook utolsó cellájával vetheti össze.

# %%
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

def rendszermatrix(k):
    k1, k2, k3 = k
    return np.array([[-(k1 + k3), k2, 0.0], [k1, -k2, 0.0], [k3, 0.0, 0.0]])

c0 = np.array([1.0, 0.0, 0.0])

# %% [markdown]
# ## 3.1. feladat – zárt alakú megoldás
# $k_1=k_2=0{,}01\ \mathrm{s^{-1}}$, $k_3=0{,}02\ \mathrm{s^{-1}}$. Számítsa ki $c_B, c_C, c_D$ értékét
# $t=100$ s-ban a sajátértékekből (3.8. képlet), és ellenőrizze `expm`-mel!

# %%
k = [0.01, 0.01, 0.02]
k1, k2, k3 = k
# TODO: sajátértékek a (3.7) képlettel
lam1 = None
lam2 = None
# TODO: cB, cC, cD a (3.8) képlettel t = 100 s-ban
# TODO: összevetés: expm(rendszermatrix(k) * 100) @ c0

# %% [markdown]
# ## 3.2. feladat – stabil lépésköz
# $k_1=k_2=1\ \mathrm{s^{-1}}$, $k_3=0{,}01\ \mathrm{s^{-1}}$. Mekkora az explicit Euler-módszer
# legnagyobb stabil lépésköze? Mekkora a lassú redukált modellé?

# %%
k = [1.0, 1.0, 0.01]
# TODO: sajátértékek (np.linalg.eigvals), dt_max = 2 / max|lambda|
# TODO: keff = k2*k3/(k1+k2) és a hozzá tartozó dt_max

# %% [markdown]
# ## 3.3. feladat – látszólagos sebességi állandó
# $k_1=0{,}04$, $k_2=0{,}05$, $k_3=0{,}0005\ \mathrm{s^{-1}}$. Számítsa ki $k_\mathrm{eff}$-et, a felezési időt,
# és a lassú redukált modell relatív hibáját $c_D$-ben $t=1000$ s-nál!

# %%
k = [0.04, 0.05, 0.0005]
# TODO

# %% [markdown]
# ## 3.4. feladat – konverziós idő Michaelis–Menten-kinetikával
# $k_1=100\ \mathrm{l/(mol\,s)}$, $k_2=20$, $k_3=10\ \mathrm{s^{-1}}$, $c_E^0=0{,}02$, $c_S^0=1\ \mathrm{mol/l}$.
# Mennyi idő alatt éri el a konverzió a 90%-ot (zárt alak és részletes modell)?

# %%
p = dict(k1=100.0, k2=20.0, k3=10.0, cE0=0.02, cS0=1.0)

def enzim_reszletes(t, y, p):
    k1, k2, k3, cE0 = p["k1"], p["k2"], p["k3"], p["cE0"]
    cS, cES = y
    r1 = k1 * cS * (cE0 - cES)
    return [-r1 + k2 * cES, r1 - (k2 + k3) * cES]

# TODO: KM, vmax, t90 a (3.31) képlettel
# TODO: részletes modell (method="Radau", dense_output=True), majd brentq a cS = 0,1 mol/l időpontra

# %% [markdown]
# ## 3.5. feladat – a kvázistacionárius közelítés érvényessége
# Ismételje meg a 3.4. feladatot $c_E^0 = 0{,}02$ és $0{,}5\ \mathrm{mol/l}$ értékkel!
# Számítsa ki a Michaelis–Menten-féle felezési időt, és a részletes modellből
# $c_S$, $c_{ES}$, $c_P$ értékét ebben az időpontban. Mit mutat $c_E^0/(c_S^0+K_M)$?

# %%
# TODO
