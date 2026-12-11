function p = oldas_parameterek()
% OLDAS_PARAMETEREK  A szilárd–folyadék reaktor (oldódás + reakció) adatai, 17. fejezet.
%   Szilárd A (benzoesav-szerű) oldódik, a folyadékban A + B -> C reakcióban fogy.
p.VF = 1;  p.rhoF = 1000;  p.mu = 1e-3;  p.cpF = 4180;    % m3, kg/m3, Pa s, J/(kg K)
p.M = 0.122;  p.rhosz = 1270;  p.cpS = 1200;               % kg/mol, kg/m3, J/(kg K)
p.D = 1e-9;  p.C = 0.6;  p.g = 9.81;  p.l0 = 1e-6;         % m2/s, Sh-korreláció, m/s2, m
p.cs_ref = 28;  p.dHold = 30e3;                            % mol/m3 (25 °C), J/mol (endoterm)
p.k_ref = 1e-4;  p.E = 40e3;  p.dHR = -60e3;               % m3/(mol s), J/mol, J/mol
p.Tref = 298.15;  p.R = 8.314;
p.UA = 2000;  p.VK = 0.1;  p.BH = 1e-3;  p.TH0 = 298.15;   % W/K, m3, m3/s, K
p.cB0 = 600;                                               % mol/m3
end
