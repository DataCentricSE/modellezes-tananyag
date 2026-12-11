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
# # 1. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 1.9. szakaszában található.
# Töltse ki a `TODO` helyeket, és vesse össze az eredményt a könyvvel!

# %%
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# %% [markdown]
# ## 1.1. feladat – modellek besorolása
# Készítsen táblázatot a négy modell besorolásáról (a)–(d) a 9 szempont szerint.

# %%
# TODO: szöveges válasz (markdown cellában)

# %% [markdown]
# ## 1.2. feladat – a tartályok ugrásválasza
# A1 = 2 m2, A2 = 1 m2, R1 = 50 s/m2, R2 = 150 s/m2, q_be = 0,01 m3/s.

# %%
A1, A2, R1, R2, q = 2.0, 1.0, 50.0, 150.0, 0.01
# TODO: A, B mátrix; stacionárius szintek; a 95%-os szinthez tartozó idők (solve_ivp + brentq)

# %% [markdown]
# ## 1.3. feladat – recirkuláció r = 0,95 visszanyeréssel

# %%
F0, X, r = 100.0, 0.25, 0.95
# TODO: g(R) = r(1-X)(F0+R); direkt iteráció és Wegstein-módszer; teljes konverzió

# %% [markdown]
# ## 1.4. feladat – az oregonátor periódusideje

# %%
# TODO: oregonátor megoldása Radau/BDF módszerrel [0, 1000]-en, csúcsok keresése (y1 > 1e4)

# %% [markdown]
# ## 1.5. feladat – másodrendű bemenet–kimenet modell Kalman-alakban

# %%
zeta, w0, K = 0.3, 0.5, 2.0
# TODO: A, B mátrix; sajátértékek; egységugrás-válasz, túllendülés, csúcsidő
