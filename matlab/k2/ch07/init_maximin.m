function C = init_maximin(Z, k)
% INIT_MAXIMIN  Kezdés „legtávolabbi pont” szabállyal: az első középpont az átlaghoz
%   legközelebbi minta, a következő mindig a már választott középpontoktól legtávolabbi.
[~, i] = min(sum((Z - mean(Z)).^2, 2));  idx = i;  dm = sum((Z - Z(i, :)).^2, 2);
for j = 2:k
    [~, i] = max(dm);  idx(j) = i;  dm = min(dm, sum((Z - Z(i, :)).^2, 2));
end
C = Z(idx, :);
end
