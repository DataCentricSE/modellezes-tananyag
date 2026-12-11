function [r, phi] = acf_pacf(y, K)
% ACF_PACF  Autokorreláció (r_k, k = 1..K) és parciális autokorreláció (phi_kk) a
%   Durbin–Levinson-rekurzióval.
y = y(:) - mean(y);  c0 = sum(y.^2);  r = zeros(K, 1);
for k = 1:K, r(k) = sum(y(1:end-k).*y(1 + k:end))/c0; end
phi = zeros(K, 1);  a = r(1);  phi(1) = a;
for k = 2:K
    pk = (r(k) - a.'*r(k - 1:-1:1))/(1 - a.'*r(1:k - 1));
    a = [a - pk*a(end:-1:1); pk];  phi(k) = pk;
end
end
