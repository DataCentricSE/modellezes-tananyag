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
# # 2. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 2.9. szakaszában található.
# Töltse ki a `TODO` helyeket, és vesse össze az eredményt a könyvvel!

# %%
import numpy as np
from scipy.integrate import solve_ivp

# %% [markdown]
# ## 2.1. feladat – lassabban telő tartály (q_ki = 0,008 m3/s)

# %%
qbe, qki, cbe, V0, Vmax = 0.010, 0.008, 50.0, 2.0, 5.0
# TODO: megtelési idő; c a megteléskor (numerikusan és zárt alakban)

# %% [markdown]
# ## 2.2. feladat – hány tartály kell (Da = 2, a csőreaktor 98%-a)?

# %%
Da = 2.0
# TODO: X_N = 1 - (1 + Da/N)^(-N); a legkisebb N, amelyre X_N >= 0,98 X_cső

# %% [markdown]
# ## 2.3. feladat – axiális diszperzió, Pe = 2, Da = 1

# %%
# TODO: véges differenciás megoldás (Danckwerts-peremfeltételek) és Wehner–Wilhelm-képlet

# %% [markdown]
# ## 2.4. feladat – fűtőteljesítmény 40 °C-hoz

# %%
rho, cp, V, q, Tbe, Tk, UA = 1000.0, 4180.0, 2.0, 0.002, 15.0, 15.0, 800.0
# TODO: Q a stacionárius energiamérlegből; időállandó

# %% [markdown]
# ## 2.5. feladat – gázáramlás fűtött csőben

# %%
T1, T2, v1 = 300.0, 600.0, 5.0
# TODO: v2 a kontinuitási egyenletből
