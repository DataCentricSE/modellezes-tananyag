function [CA, T] = cstr_dinamika(CA, T, F, CAf, Tf, Tc, dt, nlep)
% CSTR_DINAMIKA  A CSTR dinamikus modellje másodrendű prediktor–korrektor sémával, nlep lépés dt [min] lépésközzel.
%   dCA/dt = F/V (CAf - CA) - k(T) CA
%   dT/dt  = F/V (Tf - T) + (-dH)/(rho cp) k(T) CA - UA/(V rho cp) (T - Tc)
%   (paraméterek, mint a cstr_stac-ban: V = 100 L, UA = 1,5e5 J/(min K)).
%   Prediktor: félimplicit Euler-lépés (a lineáris tagok implicitek, ezért a „begyulladt”,
%   nagy hőmérsékletű ágon is stabil). Korrektor: trapézszabály – a lineáris tagok implicit
%   trapézzal, a reakciósebesség a lépés eleji és a prediktált érték átlagával.
a = 1.5e5/(100*239);  b = 5e4/239;  q = F/100;
for i = 1:nlep
    k0 = 7.2e10*exp(-8750/T);                                         % prediktor
    CAp = (CA + dt*q*CAf)/(1 + dt*(q + k0));
    Tp = (T + dt*(q*Tf + a*Tc + b*k0*CAp))/(1 + dt*(q + a));
    r = 0.5*(k0*CA + 7.2e10*exp(-8750/Tp)*CAp);                       % korrektor: átlagos reakciósebesség
    CA = max((CA + dt*(q*CAf - 0.5*q*CA - r))/(1 + 0.5*dt*q), 0);
    T = (T + dt*(q*Tf + a*Tc + b*r - 0.5*(q + a)*T))/(1 + 0.5*dt*(q + a));
end
end
