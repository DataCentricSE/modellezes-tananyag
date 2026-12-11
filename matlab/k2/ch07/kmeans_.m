function [l, C, W, it] = kmeans_(Z, C, maxit)
% KMEANS_  k-közép klaszterezés (Lloyd-algoritmus) adott kezdő középpontokból.
%   Lépések: minden pont a legközelebbi középponthoz kerül; a középpontok a klaszterek
%   átlagai; ismétlés, amíg a besorolás nem változik. W: a klaszteren belüli
%   négyzetösszeg (WCSS), it: a lépések száma. Üres klaszter középpontja nem változik.
if nargin < 3, maxit = 100; end
k = size(C, 1);  l = legkozelebbi(Z, C);
for it = 1:maxit
    for j = 1:k, if any(l == j), C(j, :) = mean(Z(l == j, :), 1); end, end
    ln = legkozelebbi(Z, C);
    if isequal(ln, l), break; end
    l = ln;
end
W = sum(sum((Z - C(l, :)).^2));
end

function l = legkozelebbi(Z, C)
D = zeros(size(Z, 1), size(C, 1));
for j = 1:size(C, 1), D(:, j) = sum((Z - C(j, :)).^2, 2); end
[~, l] = min(D, [], 2);
end
