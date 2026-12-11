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
# # 5. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 5.5. szakaszában található. Töltse ki a `TODO` helyeket!

# %%
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# %% [markdown]
# ## 5.1. feladat – a 2-ciklus (alfa = 3,2)

# %%
# TODO: n_{1,2} = ((alfa+1) -/+ sqrt((alfa+1)(alfa-3))) / (2 alfa); g'(n1) g'(n2)

# %% [markdown]
# ## 5.2. feladat – Ljapunov-exponens (alfa = 3,5 és 3,75)

# %%
# TODO: 500 átmeneti lépés után 1e5 lépésre átlagolt ln|alfa (1 - 2 n_k)|

# %% [markdown]
# ## 5.3. feladat – a Lorenz-modell Hopf-pontja

# %%
sigma, b = 10.0, 8 / 3
# TODO: a konvekciós munkapont Jacobi-mátrixának max. valós részű sajátértéke = 0, brentq a [20, 30] intervallumon

# %% [markdown]
# ## 5.4. feladat – a Lorenz-attraktor Ljapunov-exponense (Benettin-módszer)

# %%
# TODO: két pálya, 1 időegységenként visszaállítva d0 = 1e-8 távolságra, 200 időegység

# %% [markdown]
# ## 5.5. feladat – a logisztikus differenciálegyenlet explicit Euler-megoldása

# %%
# TODO: n_{k+1} = n_k + h n_k (1 - n_k), h = 0,5; 1,5; 2,2; 2,7
