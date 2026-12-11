function yh = fa_becsul(T, X)
% FA_BECSUL  A regressziós fa becslése: minden minta a gyökérből a levélig halad.
yh = zeros(size(X, 1), 1);
for i = 1:size(X, 1)
    k = 1;
    while T(k, 1) > 0
        if X(i, T(k, 1)) < T(k, 2), k = T(k, 3); else, k = T(k, 4); end
    end
    yh(i) = T(k, 5);
end
end
