function dy = csorgedezo_agy(z, y, p)
% CSORGEDEZO_AGY  Stacionárius, egyenáramú csörgedező ágy (dugattyús gáz és folyadék).
%   y = [cGO; cLO; cLA]; a gáz–folyadék átadás forrás, a katalizátoron fogyó O2 és A nyelő.
cGO = y(1);  cLO = y(2);  cLA = max(y(3), 0);
NGL = p.bLaL*(p.H*cGO - cLO);                   % gáz -> folyadék [mol/(m3 s)]
J = helyi_sebesseg(cLO, cLA, p);
dy = [-NGL/p.uG; (NGL - J)/p.uL; -J/p.uL];
end
