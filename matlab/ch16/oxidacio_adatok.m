function d = oxidacio_adatok()
% OXIDACIO_ADATOK  Az o-xilol levegős oxidációjának tervezési adatai (16. fejezet).
%   o-xilol + 1,5 O2 -> o-toluilsav + H2O;  p = 13,6 bar, T = 160 °C.
%   Mértékegységek: kmol, m3, h, bar.
d.termeles = 27.5;          % kmol/h elreagáló xilol (B)
d.nu = 1.5;                 % mol O2 / mol xilol
d.L = 24.4;                 % folyadékáram [m3/h]
d.G = 245;                  % levegőáram [kmol/h] (25 % O2-felesleg)
d.pt = 13.6;                % össznyomás [bar]
d.pAbe = 0.21*d.pt;         % belépő O2 parciális nyomás [bar]
d.H = 126.6;                % Henry-állandó, pA = H cA [m3 bar/kmol]
d.k = 2400;                 % pszeudo-elsőrendű sebességi együttható, rB = k cA [1/h]
d.D = 5.2e-6;               % O2 diffúziós tényezője xilolban [m2/h]
d.rho = 750;  d.mu = 0.828; % kg/m3, kg/(m h)
d.betaL = 4.14e-4*3600;     % folyadékoldali anyagátadási tényező [m/h] (Calderbank)
end
