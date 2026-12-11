function [z, c] = axialis_diszperzio(Pe, Da, n)
% AXIALIS_DISZPERZIO  Stacionárius csőreaktor axiális diszperzióval,
% elsőrendű reakcióval, dimenziótlan alakban, véges differenciákkal:
%   (1/Pe) c'' - c' - Da c = 0,   c(0) - c'(0)/Pe = 1,   c'(1) = 0  (Danckwerts)
%   z – dimenziótlan hossz (n+1 pont), c – dimenziótlan koncentráció (c/c_be)
h = 1/n;  N = n + 1;
a = 1/(Pe*h^2) + 1/(2*h);                 % c_{i-1} együtthatója
b = -2/(Pe*h^2) - Da;                     % c_i együtthatója
d = 1/(Pe*h^2) - 1/(2*h);                 % c_{i+1} együtthatója
M = spdiags([a*ones(N,1) b*ones(N,1) d*ones(N,1)], [-1 0 1], N, N);
r = zeros(N, 1);
% belépés: fiktív pont c_{-1} = c_1 - 2 h Pe (c_0 - 1)
M(1,1) = b - a*2*h*Pe;   M(1,2) = a + d;   r(1) = -a*2*h*Pe;
% kilépés: fiktív pont c_{n+1} = c_{n-1}
M(N,N-1) = a + d;
c = M \ r;   z = linspace(0, 1, N)';
end
