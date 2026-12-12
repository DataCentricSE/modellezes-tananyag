"""A II. kötet átnézésekor bekerült eredmények független újraszámolása (más kóddal, könyvtári
függvényekkel): gradiens boosting és relaxed LASSO (4. fej.), ARX soft sensor (9. fej.),
katalizátor-MDP és a szabályozók (10. fej.). Futtatás a repó gyökeréből:
    python ellenorzes/fuggetlen_kotet2.py
"""
import numpy as np
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.linear_model import Lasso, LinearRegression

rmse = lambda a, b: float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))

# --- 4.5. példa: gradiens boosting a CCPP adatokon (könyv: teszt RMSE 3,106) -------------
C = np.loadtxt("adatok/ccpp.csv", delimiter=",", skiprows=1)
X, y = C[:, :4], C[:, 4]; te = np.arange(1, len(y) + 1) % 4 == 0; tr = ~te
gb = GradientBoostingRegressor(n_estimators=200, max_depth=6, learning_rate=0.3, min_samples_leaf=5, random_state=0).fit(X[tr], y[tr])
print(f"4.5 boosting (sklearn): teszt RMSE = {rmse(y[te], gb.predict(X[te])):.3f}   [könyv: 3.106]")

# --- 4.4. példa: relaxed LASSO a desztillációs torony adatain (könyv: 4 változó, 1,062) ---
import csv
with open("adatok/distillation-tower.csv") as f: sorok = list(csv.reader(f))
nevek = sorok[0][1:-1]; D = np.array([[float(v) for v in s[1:]] for s in sorok[1:]])
Xd, yd = D[:, :-1], D[:, -1]; trd = np.arange(len(yd)) < 177; ted = ~trd
Z = (Xd - Xd[trd].mean(0)) / Xd[trd].std(0, ddof=1)
# a könyv célfüggvénye (1/2n)||y - Zw||^2 + lambda ||w||_1  -> sklearn alpha = lambda
las = Lasso(alpha=0.562, max_iter=200000, tol=1e-10).fit(Z[trd], yd[trd]); S = las.coef_ != 0
ols = LinearRegression().fit(Z[trd][:, S], yd[trd])
print(f"4.4 relaxed LASSO (sklearn): {S.sum()} változó: {', '.join(np.array(nevek)[S])}; teszt RMSE = {rmse(yd[ted], ols.predict(Z[ted][:, S])):.3f}   [könyv: 4 változó, 1.062]")

# --- 9.4. példa: ARX soft sensor (könyv: h = 14: AR 0,1214, FIR 0,1278, ARX 0,0669) -------
B = np.loadtxt("adatok/debutanizer.csv", delimiter=",", skiprows=1); U, yb = B[:, :7], B[:, 7]; nb = len(yb)
hs = 20 + (nb - 20) // 2
for h in (1, 5, 10, 14, 20):
    t = np.arange(21, nb); ta = t < hs                       # 0-alapú: t = 21..nb-1 <=> MATLAB 22..nb
    Fu = np.hstack([U[t - l] for l in (0, 5, 10, 15, 20)]); Fy = np.c_[yb[t - h], yb[t - h - 1]]
    e = [rmse(yb[t[~ta]], LinearRegression().fit(F[ta], yb[t[ta]]).predict(F[~ta])) for F in (Fy, Fu, np.c_[Fu, Fy])]
    print(f"9.4 h = {h:2d}: AR {e[0]:.4f}, FIR {e[1]:.4f}, ARX {e[2]:.4f}")

# --- 10.2. példa: katalizátor-MDP – az optimális stratégia értéke lineáris egyenletrendszerből
akt, p, g = np.array([1, 0.8, 0.55, 0.3]), 0.3, 0.95
def ertek(strat):                                            # strat[s] = 0: üzemel, 1: regenerál
    A, b = np.eye(4), np.zeros(4)
    for s in range(4):
        if strat[s] == 0: A[s, s] -= g * (1 - p); A[s, min(s + 1, 3)] -= g * p; b[s] = 10 * akt[s]
        else: A[s, 0] -= g; b[s] = -12
    return np.linalg.solve(A, b)
import itertools
legjobb = max(itertools.product([0, 1], repeat=4), key=lambda st: ertek(st).sum())
print(f"10.2 optimális stratégia (0 = üzemel, 1 = regenerál): {legjobb}, V = {np.round(ertek(legjobb), 2)}   [könyv: (0,0,1,1); 132.78 120.98 114.14 114.14]")
print(f"     soha: {ertek((0,0,0,0))[0]:.2f}, csak kimerülten: {ertek((0,0,0,1))[0]:.2f}, enyhe romlásnál: {ertek((0,1,1,1))[0]:.2f}   [könyv: 98.99, 131.70, 102.41]")

# --- 10.3. példa: a szabályozás nélküli, a P- és a PI-szabályozott CSTR pontos ODE-megoldóval (könyv: 5,654; 1,905; 0,536)
from scipy.integrate import solve_ivp
def pm(n, s):
    u = np.empty(n)
    for i in range(n): s = (16807 * s) % 2147483647; u[i] = s / 2147483647
    return u, s
def jobb(t, x, Tf, Tc):
    k = 7.2e10 * np.exp(-8750 / x[1]); a = 1.5e5 / (100 * 239)
    return [1 - x[0] - k * x[0], Tf - x[1] + 5e4 / 239 * k * x[0] - a * (x[1] - Tc)]
def epizod(mod, s):
    x = np.array([0.606, 344.1]); u, s = pm(4, s); Tf = 350 + 30 * (u - 0.5); I = 0.0; J = 0.0
    for k in range(100):
        e = x[1] - 344.1
        if mod == "nincs": Tc = 330.0
        elif mod == "P": Tc = min(max(330 - 0.5 * e, 324), 336)
        else:
            I += 0.4 * e; Tc = 330 - 0.1 * e - I
            if Tc < 324 or Tc > 336: I -= 0.4 * e; Tc = min(max(Tc, 324), 336)
        x = solve_ivp(jobb, [0, 0.5], x, args=(Tf[k // 25], Tc), method="LSODA", rtol=1e-8, atol=1e-10).y[:, -1]
        J += (x[1] - 344.1) ** 2 / 100
    return J, s
for mod in ("nincs", "P", "PI"):
    s = 5000; Js = []
    for _ in range(20): j, s = epizod(mod, s); Js.append(j)
    print(f"10.3 {mod:5s}: átlagos négyzetes eltérés {np.mean(Js):.3f} K^2 (LSODA; könyv, prediktor–korrektor séma: 5.654 / 1.905 / 0.536)")
