function c = rm2_lassu(t, k, c0)
% RM2_LASSU  Lassú redukált modell: cC = K*cB (kvázi-egyensúly), csak B -> D lép.
if nargin < 3, c0 = 1; end
keff = k(3)*k(2)/(k(1)+k(2));     % látszólagos sebességi állandó
s = c0*exp(-keff*t);              % s = cB + cC
c = [s*k(2)/(k(1)+k(2)); s*k(1)/(k(1)+k(2)); c0 - s];
end
