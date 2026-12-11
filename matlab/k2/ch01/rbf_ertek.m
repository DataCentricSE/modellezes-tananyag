function s = rbf_ertek(x, X, w, eps)
% RBF_ERTEK  Az RBF surrogate modell értéke az x pontokban (m x d).
r2 = sum((permute(x, [1 3 2]) - permute(X, [3 1 2])).^2, 3);
s = exp(-eps^2*r2)*w;
end
