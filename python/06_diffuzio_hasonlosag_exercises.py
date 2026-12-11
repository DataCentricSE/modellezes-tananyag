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
# # 6. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 6.8. szakaszában található. Töltse ki a `TODO` helyeket!

# %%
import numpy as np
from scipy.special import erfc
D, k, c0 = 1.5e-9, 100.0, 0.1

# %% [markdown]
# ## 6.1. feladat – a reakciózóna vastagsága

# %%
# TODO: c(x)/c0 = (1 + x/l)^-2 = 0,1, l = sqrt(6 D/(k c0))

# %% [markdown]
# ## 6.2. feladat – mikor stacionárius a rendszer?

# %%
# TODO: t95 = 5/(6 k c0) ln 20; numerikus: explicit séma, |j/j_st - 1| < 0,01

# %% [markdown]
# ## 6.3. feladat – az explicit séma stabilitási határa

# %%
# TODO: dt_krit = dx^2 / (2 D + k c0 dx^2), próba 0,99 és 1,01 dt_krit lépésközzel

# %% [markdown]
# ## 6.4. feladat – hasonlósági átszámítás

# %%
# TODO: t_c, L_c, j_st aránya c0 kétszerezésekor

# %% [markdown]
# ## 6.5. feladat – hővezetési analógia

# %%
a, lam = 1.4e-7, 0.6
# TODO: T(1 mm, 10 s) erfc-vel, q = lam (T0 - T*)/sqrt(pi a t), sqrt(a/D)
