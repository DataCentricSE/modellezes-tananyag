function [idx, s] = pm_minta(N, s)
% PM_MINTA  Visszatevéses mintavétel (bootstrap) N elemből a Park–Miller-féle
%   lineáris kongruens generátorral: s <- 16807 s mod (2^31 - 1). Determinisztikus,
%   ezért a MATLAB- és a Python-változat ugyanazokat a mintákat kapja.
idx = zeros(N, 1);
for i = 1:N
    s = mod(16807*s, 2147483647);
    idx(i) = floor(s/2147483647*N) + 1;
end
end
