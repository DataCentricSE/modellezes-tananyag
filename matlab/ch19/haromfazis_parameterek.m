function p = haromfazis_parameterek()
% HAROMFAZIS_PARAMETEREK  Csörgedező ágyas reaktor adatai (19. fejezet, szemléltető értékek).
%   A + O2 -> S + H2O Pt-katalizátoron (pl. glükóz oxidációja), 50 °C, 1 bar tiszta O2.
p.H = 0.03;            % c*_L = H c_G (dimenziótlan oldhatóság)
p.cG0 = 37;            % O2 a gázban [mol/m3]
p.cA0 = 50;            % A a belépő folyadékban [mol/m3]
p.uG = 0.02;  p.uL = 0.002;   % látszólagos sebességek [m/s]
p.LR = 3;              % ágymagasság [m]
p.bLaL = 0.05;         % gáz–folyadék átadás, beta_L a_L [1/s]
p.bSaS = 0.2;          % folyadék–szilárd átadás, beta_S a_S [1/s]
p.epsS = 0.6;          % katalizátor térfogathányada az ágyban
p.k = 0.05;  p.K = 0.01;      % r = k cA/(1 + K cA) * cO2 [mol/(m3 kat. s)], m3/mol
p.R = 1.5e-3;  p.De = 1e-9;   % szemcsesugár [m], effektív diffúziós tényező O2-re [m2/s]
end
