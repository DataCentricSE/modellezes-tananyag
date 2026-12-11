function [b, W, P, q] = pls1_nipals(X, y, K)
% PLS1_NIPALS  Egy célváltozós PLS-regresszió a NIPALS-algoritmussal.
%   X: centrált (standardizált) bemenetek, y: centrált célváltozó, K: látens változók száma.
%   Minden komponensben: w = X'y/|X'y| (súly), t = X w (score), p = X't/t't (X loading),
%   q = y't/t't (y loading), majd X és y deflációja. A regressziós együtthatók:
%   b = W (P'W)^(-1) q, így y_becsült = X b.
[~, m] = size(X);  W = zeros(m, K);  P = zeros(m, K);  q = zeros(K, 1);
for h = 1:K
    w = X.'*y;  w = w/norm(w);  t = X*w;  tt = t.'*t;
    P(:, h) = X.'*t/tt;  q(h) = y.'*t/tt;  W(:, h) = w;
    X = X - t*P(:, h).';  y = y - q(h)*t;
end
b = W*((P.'*W)\q);
end
