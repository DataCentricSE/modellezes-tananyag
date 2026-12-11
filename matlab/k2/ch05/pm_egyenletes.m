function [u, s] = pm_egyenletes(n, s)
% PM_EGYENLETES  n darab (0,1)-beli egyenletes eloszlású szám a Park–Miller-féle
%   generátorral (s <- 16807 s mod (2^31 - 1)); determinisztikus, a Python-változattal azonos.
u = zeros(n, 1);
for i = 1:n
    s = mod(16807*s, 2147483647);  u(i) = s/2147483647;
end
end
