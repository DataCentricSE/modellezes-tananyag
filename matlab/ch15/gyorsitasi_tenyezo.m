function [Efilm, Ehig, Edan] = gyorsitasi_tenyezo(Ha)
% GYORSITASI_TENYEZO  Gyorsítási tényező (E = j_kém/j_fiz, cAF = 0) a három elmélet szerint.
%   Ha = sqrt(k D)/beta (Hatta-szám); a fizikai beta mindhárom elméletben ugyanaz.
%   Penetráció (Higbie): beta = 2 sqrt(D/(pi t*)) -> k t* = 4 Ha^2/pi.
Efilm = Ha./tanh(Ha);
kt = 4*Ha.^2/pi;
Ehig = (sqrt(pi*kt)/2).*((1 + 1./(2*kt)).*erf(sqrt(kt)) + exp(-kt)./sqrt(pi*kt));
Edan = sqrt(1 + Ha.^2);
end
