function [w, eps_opt, loo] = rbf_illeszt(X, y, epsl)
% RBF_ILLESZT  Gauss-féle radiális bázisfüggvényes (RBF) interpoláló surrogate modell.
%   s(x) = sum_i w_i exp(-(eps ||x - x_i||)^2);  X: n x d (skálázott), y: n x 1.
%   Az alakparamétert (eps) a leave-one-out hibából választjuk (Rippa-képlet: e_i = w_i/(A^-1)_ii).
r2 = sum((permute(X, [1 3 2]) - permute(X, [3 1 2])).^2, 3);
loo = zeros(size(epsl));
for k = 1:numel(epsl)
    A = exp(-epsl(k)^2*r2);  Ai = inv(A);
    loo(k) = sqrt(mean((Ai*y./diag(Ai)).^2));
end
[~, i] = min(loo);  eps_opt = epsl(i);
w = exp(-eps_opt^2*r2)\y;
end
