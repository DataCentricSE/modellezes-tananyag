function dF = metanol_reaktor(~, F, T, P, W)
% METANOL_REAKTOR  Izoterm, izobár, katalitikus csőreaktor (RPlug) anyagmérlege.
%   Független változó: xi = w/W (a katalizátortömeg hányada, 0...1); W – teljes katalizátortömeg [kg].
%   F = [CO CO2 H2 H2O CH3OH] moláris áramok [kmol/h], T [K], P [Pa].  dF/dxi [kmol/h].
%   1: CO2 + 3 H2 <-> CH3OH + H2O,   2: CO2 + H2 <-> CO + H2O
nu = [ 0  1;     % CO
      -1 -1;     % CO2
      -3 -1;     % H2
       1  1;     % H2O
       1  0];    % CH3OH
p = P*F(:)/sum(F);
dF = W*3600*nu*metanol_sebesseg(p, T).';
end
