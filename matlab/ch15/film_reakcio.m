function [j0, jd, prof] = film_reakcio(Ha, cs, cF, z)
% FILM_REAKCIO  Kvázistacionárius filmmodell elsőrendű reakcióval (kemiszorpció).
%   D c'' = k c, c(0) = c*, c(delta) = cF.  Ha = delta*sqrt(k/D).
%   j0 = j(x=0)/beta  – a határfelületen belépő áram  (beta = D/delta),
%   jd = j(x=delta)/beta – a főrészbe átlépő áram,
%   prof – c(z)/c* a z = x/delta pontokban (ha z meg van adva).
j0 = Ha*(cs/tanh(Ha) - cF/sinh(Ha));
jd = Ha*(cs/sinh(Ha) - cF/tanh(Ha));
prof = [];
if nargin > 3
    prof = (cs*sinh(Ha*(1 - z)) + cF*sinh(Ha*z))/(sinh(Ha)*cs);
end
end
