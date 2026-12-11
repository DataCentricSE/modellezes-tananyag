function [yh, sse, L, Bt, S] = holt_winters(y, m, alfa, beta, gamma, h)
% HOLT_WINTERS  Additív Holt-Winters-módszer (szint, trend, m periódusú szezonalitás).
%   Kezdőértékek: szint = az első szezon átlaga, trend = a második és az első szezon
%   átlagának különbsége / m, szezonális indexek = az első szezon eltérései az átlagától.
%   yh: az egylépéses becslések (n x 1, az első m elem NaN), majd h lépéses előrejelzés.
%   beta = 0 és gamma = 0 sem tiltott; beta = [] esetén nincs trend (egyszerű simítás + szezon).
n = numel(y);  l = mean(y(1:m));  b = (mean(y(m + 1:2*m)) - mean(y(1:m)))/m;
if isempty(beta), b = 0; beta = 0; end
s = y(1:m) - l;  s = s(:);  yh = NaN(n + h, 1);  sse = 0;
L = NaN(n, 1);  Bt = NaN(n, 1);  S = NaN(n, 1);
for t = m + 1:n
    j = mod(t - 1, m) + 1;                          % a szezon j-edik eleme
    yh(t) = l + b + s(j);  e = y(t) - yh(t);  sse = sse + e^2;
    lo = l;  bo = b;
    l = alfa*(y(t) - s(j)) + (1 - alfa)*(lo + bo);              % szint
    b = beta*(l - lo) + (1 - beta)*bo;                          % trend
    s(j) = gamma*(y(t) - lo - bo) + (1 - gamma)*s(j);           % szezonális index
    L(t) = l;  Bt(t) = b;  S(t) = s(j);
end
for k = 1:h, j = mod(n + k - 1, m) + 1;  yh(n + k) = l + k*b + s(j); end
end
