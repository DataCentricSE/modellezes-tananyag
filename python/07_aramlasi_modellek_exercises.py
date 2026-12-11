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
# # 7. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 7.7. szakaszában található. Töltse ki a `TODO` helyeket!

# %%
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import brentq
tm_ = np.array([0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12.])
cm_ = np.array([0, 0.32, 0.92, 1.2, 1.42, 1.3, 1.15, 0.9, 0.75, 0.4, 0.25, 0.09, 0.05, 0.01, 0])

# %% [markdown]
# ## 7.1. feladat – holttér

# %%
# TODO: aktív térfogat = B * t_átl

# %% [markdown]
# ## 7.2. feladat – dugóáram + TKE a momentumok módszerével

# %%
# TODO: t_m = sqrt(s2), t_p = t_átl - t_m; négyzetes hibaösszeg

# %% [markdown]
# ## 7.3. feladat – axiális diszperziós modell

# %%
# TODO: 2/Pe - 2/Pe^2 (1 - exp(-Pe)) = s2/t_átl^2

# %% [markdown]
# ## 7.4. feladat – szegregált áramlás

# %%
# TODO: c = int c_szakaszos(t) E(t) dt, c_szakaszos = cbe/(1 + k cbe t)

# %% [markdown]
# ## 7.5. feladat – tartályszám tervezése

# %%
# TODO: stacionárius kaszkád tau_i = 3/N, amíg c_N < 0,15
