function [X, s] = cstr_uzemmod(n, Fn, Tcn, s)
% CSTR_UZEMMOD  n minta a CSTR egy üzemmódjából (termékfajtájából): a betáplálás
%   térfogatárama Fn [L/min], a hűtőközeg hőmérséklete Tcn [K] körül ingadozik.
%   Oszlopok, mint a cstr_adatok-ban: F, cAf, Tf, Tc, T, cA, Q. s: a generátor állapota.
[Z, s] = pm_normal(11*n, s);  Z = reshape(Z, 11, n).';  X = zeros(n, 7);
for i = 1:n
    z = Z(i, :);
    F = Fn + 2*z(1);  CAf = 1 + 0.02*z(2);  Tf = 350 + z(3);  Tc = Tcn + 0.8*z(4);
    [T, CA] = cstr_stac(F, CAf, Tf, Tc, 1.5e5, 7.2e10);  Q = 1.5e5*(T - Tc)/60000;
    X(i, :) = [F + 0.5*z(5), CAf + 0.005*z(6), Tf + 0.2*z(7), Tc + 0.2*z(8), T + 0.2*z(9), ...
               CA + 0.005*z(10), Q*(1 + 0.01*z(11))];
end
end
