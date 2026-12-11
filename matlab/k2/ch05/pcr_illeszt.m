function b = pcr_illeszt(X, y, K)
% PCR_ILLESZT  Főkomponens-regresszió: az X (centrált, standardizált) első K
%   főkomponensére illesztett legkisebb négyzetes modell, visszaírva az eredeti változókra.
[~, ~, V] = svd(X, 'econ');  V = V(:, 1:K);  T = X*V;
b = V*((T.'*T)\(T.'*y));
end
