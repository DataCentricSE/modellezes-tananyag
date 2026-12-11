function c = knn_osztaly(I, ytr, k, C)
% KNN_OSZTALY  k legközelebbi szomszéd többségi szavazása. I: a szomszédok indexei
%   távolság szerint rendezve (knn_szomszedok). Holtversenynél az az osztály nyer,
%   amelynek a legközelebbi tagja előbb következik.
c = zeros(size(I, 1), 1);
for i = 1:size(I, 1)
    yk = ytr(I(i, 1:k));  cnt = accumarray(yk(:), 1, [C 1]);  mx = max(cnt);
    c(i) = yk(find(cnt(yk) == mx, 1));
end
end
