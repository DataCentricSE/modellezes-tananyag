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
# # 4. fejezet – Feladatok
#
# A feladatok szövege és megoldása a könyv 4.6. szakaszában található. Töltse ki a `TODO` helyeket!

# %%
import numpy as np
from scipy.optimize import brentq, minimize_scalar
mumax, km, kI, Sbe, Y = 0.53, 0.12, 0.4545, 4.0, 0.4

# %% [markdown]
# ## 4.1. feladat – kimosódás és maximális termelékenység

# %%
# TODO: Dkrit = mu(Sbe); P(D) = D*Y*(Sbe - S(D)) maximuma

# %% [markdown]
# ## 4.2. feladat – a lineáris modell érvényessége (D = 0,33 és 0,45 1/h)

# %%
# TODO: A, B a munkapontban (D = 0,3); dx = -A^{-1} B du; összevetés a nemlineáris stacionárius állapottal

# %% [markdown]
# ## 4.3. feladat – a bistabilitás tartománya

# %%
# TODO: mu_inh(Sbe) és az inhibíciós mu maximuma (S* = sqrt(km/kI))

# %% [markdown]
# ## 4.4–4.5. feladat – ragadozó–zsákmány: lengésidő, Hopf-pont

# %%
q = dict(D=0.15, mu1max=0.8, KS=5.0, Sbe=30.0, YS=2.0, YX=1.5, KX=5.0)
# TODO: stacionárius állapot, Jacobi-mátrix, sajátértékek; Hopf-pont brentq-val
