function I = knn_szomszedok(Zt, Zq, kmax)
% KNN_SZOMSZEDOK  A kmax legközelebbi tanítóminta indexei minden lekérdezett mintához
%   (euklideszi távolság a skálázott térben; azonos távolságnál a kisebb index előbb).
I = zeros(size(Zq, 1), kmax);
for i = 1:size(Zq, 1)
    d = sum((Zt - Zq(i, :)).^2, 2);
    [~, o] = sort(d);  I(i, :) = o(1:kmax).';
end
end
