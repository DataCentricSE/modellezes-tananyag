function [X, s] = cstr_adatok(n, hiba, s)
% CSTR_ADATOK  n „üzemi” minta a hűtött CSTR-ből; a bemenetek a névleges érték körül
%   ingadoznak, a mérések zajosak. Oszlopok: F [L/min], CAf [mol/L], Tf [K], Tc [K],
%   T [K], CA [mol/L], Q [kW] (elvont hőáram).
%   hiba: ''             normál üzem
%         'hutes'        a hőátadás romlása (lerakódás): UA 20 %-kal kisebb
%         'szenzor'      a reaktor-hőmérséklet mérésének +1,5 K eltolódása
%         'katalizator'  a katalizátor dezaktiválódása: k0 30 %-kal kisebb
%         'betap'        a betáplálás koncentrációja 0,1 mol/L-rel nagyobb
%   s: a véletlenszám-generátor állapota (be és ki).
[Z, s] = pm_normal(11*n, s);  Z = reshape(Z, 11, n).';
X = zeros(n, 7);
for i = 1:n
    z = Z(i, :);
    F = 100 + 4*z(1);  CAf = 1 + 0.03*z(2);  Tf = 350 + 2*z(3);  Tc = 330 + 1.5*z(4);
    UA = 1.5e5;  k0 = 7.2e10;
    switch hiba
        case 'hutes', UA = 0.8*UA;
        case 'katalizator', k0 = 0.7*k0;
        case 'betap', CAf = CAf + 0.1;
    end
    [T, CA] = cstr_stac(F, CAf, Tf, Tc, UA, k0);  Q = UA*(T - Tc)/60000;
    if strcmp(hiba, 'szenzor'), Tm = T + 1.5; else, Tm = T; end
    X(i, :) = [F + 0.5*z(5), CAf + 0.005*z(6), Tf + 0.2*z(7), Tc + 0.2*z(8), Tm + 0.2*z(9), ...
               CA + 0.005*z(10), Q*(1 + 0.01*z(11))];
end
end
