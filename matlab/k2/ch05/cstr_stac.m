function [T, CA] = cstr_stac(F, CAf, Tf, Tc, UA, k0)
% CSTR_STAC  Exoterm, elsőrendű reakció (A -> B) hűtött tartályreaktorban: az állandósult
%   állapot hőmérséklete [K] és koncentrációja [mol/L] felezéses gyökkereséssel.
%   Komponensmérleg: 0 = F (CAf - CA) - V k(T) CA       ->  CA = F CAf / (F + V k(T))
%   Energiamérleg:   0 = F (Tf - T) + (-dH) V k CA/(rho cp) - UA (T - Tc)/(rho cp)
%   V = 100 L, rho = 1000 g/L, cp = 0,239 J/(g K), -dH = 5e4 J/mol, E/R = 8750 K;
%   F [L/min], UA [J/(min K)], k0 [1/min]. A paraméterekkel az állandósult állapot egyértelmű.
a = 280;  b = 450;
for i = 1:200
    m = (a + b)/2;
    if hoegyensuly(m, F, CAf, Tf, Tc, UA, k0) > 0, a = m; else, b = m; end
end
T = (a + b)/2;  [~, CA] = hoegyensuly(T, F, CAf, Tf, Tc, UA, k0);
end

function [g, CA] = hoegyensuly(T, F, CAf, Tf, Tc, UA, k0)
% Az energiamérleg maradéka adott T-nél (a koncentrációt a komponensmérleg adja).
k = k0*exp(-8750/T);  CA = F*CAf/(F + 100*k);
g = F*(Tf - T) + 5e4*100*k*CA/(1000*0.239) - UA/(1000*0.239)*(T - Tc);
end
