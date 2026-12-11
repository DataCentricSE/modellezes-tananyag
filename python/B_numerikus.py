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
# # B függelék – Numerikus módszerek: merev differenciálegyenletek
#
# *A könyvben közölt MATLAB-kód (`matlab/chB/fejezetB_peldak.m`) Python-változata.*

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True})

def robertson(t, y):
    return [-0.04 * y[0] + 1e4 * y[1] * y[2], 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1]**2, 3e7 * y[1]**2]

# %%
for tv in [1, 40]:
    for m in ["RK45", "BDF"]:
        s = solve_ivp(robertson, [0, tv], [1, 0, 0], method=m, rtol=1e-6, atol=1e-10)
        print(f"t = {tv:2d}: {m:5s} {len(s.t)-1:6d} lépés, y = [{s.y[0,-1]:.4f} {s.y[1,-1]:.3e} {s.y[2,-1]:.4f}]")
y = s.y[:, -1]
J = np.array([[-0.04, 1e4 * y[2], 1e4 * y[1]], [0.04, -1e4 * y[2] - 6e7 * y[1], -1e4 * y[1]], [0, 6e7 * y[1], 0]])
ev = np.sort(np.linalg.eigvals(J).real)
print(f"sajátértékek t = 40-nél: {ev[0]:.3e}, {ev[1]:.3e} és ~0; merevségi arány: {ev[0]/ev[1]:.2e}")
plt.loglog(s.t[1:], s.y[0, 1:], "b", s.t[1:], 1e4 * s.y[1, 1:], "r--", s.t[1:], s.y[2, 1:], "k-.")
plt.legend(["y1", "1e4 y2", "y3"]); plt.xlabel("t"); plt.show()
