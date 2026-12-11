function [CA, T] = cstr_dinamika(CA, T, F, CAf, Tf, Tc, dt, nlep)
% CSTR_DINAMIKA  A CSTR dinamikus modellje félimplicit Euler-módszerrel, nlep lépés dt [min] lépésközzel.
%   dCA/dt = F/V (CAf - CA) - k(T) CA
%   dT/dt  = F/V (Tf - T) + (-dH)/(rho cp) k(T) CA - UA/(V rho cp) (T - Tc)
%   (paraméterek, mint a cstr_stac-ban: V = 100 L, UA = 1,5e5 J/(min K)).
%   A koncentráció és a hőmérséklet lineáris tagjait implicit módon számítjuk: így a
%   séma a „begyulladt” (nagy hőmérsékletű) ágon is stabil marad.
a = 1.5e5/(100*239);
for i = 1:nlep
    k = 7.2e10*exp(-8750/T);
    CA = (CA + dt*F/100*CAf)/(1 + dt*(F/100 + k));
    T = (T + dt*(F/100*Tf + a*Tc + 5e4/239*k*CA))/(1 + dt*(F/100 + a));
end
end
