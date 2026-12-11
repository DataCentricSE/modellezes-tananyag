function r = metanol_sebesseg(p, T)
% METANOL_SEBESSEG  Metanolszintézis LHHW-kinetikája (Bussche és Froment, Aspen-kompatibilis alak).
%   p = [pCO pCO2 pH2 pH2O pCH3OH] parciális nyomások [Pa], T [K].
%   r = [r1 r2] [kmol/(kg kat. s)]:
%   1: CO2 + 3 H2 <-> CH3OH + H2O,   2: CO2 + H2 <-> CO + H2O
p = max(p, 0);
pCO = p(1);  pCO2 = p(2);  pH2 = max(p(3), 1);  pH2O = p(4);  pM = p(5);
ads = 1 + 3453.38*pH2O/pH2 + 1.578e-3*exp(2068.44/T)*sqrt(pH2) + 6.62e-16*exp(14928.915/T)*pH2O;
r1 = (1.07e-13*exp(4413.76/T)*pCO2*pH2 - 4.182e7*exp(-2645.966/T)*pM*pH2O/pH2^2)/ads^3;
r2 = (122*exp(-11398.24/T)*pCO2 - 1.1412*exp(-6624.98/T)*pCO*pH2O/pH2)/ads;
r = [r1 r2];
end
