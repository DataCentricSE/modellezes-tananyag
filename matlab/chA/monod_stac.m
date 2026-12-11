function [X, S] = monod_stac(D, th, Sbe)
% MONOD_STAC  Monod-kinetikájú kemosztát stacionárius állapota (a kimosódás figyelembevételével).
%   th = [mu_max Ks Y]; D – hígítási sebesség(ek) [1/h]; Sbe – betáplált szubsztrát [g/l].
S = th(2)*D./(th(1) - D);
S(D >= th(1) | S > Sbe) = Sbe;                  % kimosódás: X = 0, S = Sbe
X = th(3)*(Sbe - S);
end
