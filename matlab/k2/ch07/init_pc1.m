function C = init_pc1(Z, k)
% INIT_PC1  Determinisztikus k-közép kezdés: a mintákat az első főkomponens szerint
%   rendezzük, és a (j - 0,5)/k kvantiliseknél lévő mintákat választjuk középpontnak.
[~, ~, V] = svd(Z - mean(Z), 'econ');  [~, o] = sort(Z*V(:, 1));  n = size(Z, 1);
C = Z(o(floor(((1:k) - 0.5)*n/k) + 1), :);
end
