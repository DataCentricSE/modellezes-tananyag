function [w, iter] = lasso_cd(Z, y, lambda, w0, tol, maxit)
% LASSO_CD  LASSO-regresszió koordinátánkénti csökkentéssel (coordinate descent).
%   min_w 1/(2n) ||y - Z w||^2 + lambda ||w||_1, ahol Z standardizált, y centrált.
%   w0: kezdőérték (melegindítás az útvonal mentén), tol: a legnagyobb lépés küszöbe.
if nargin < 4 || isempty(w0), w0 = zeros(size(Z, 2), 1); end
if nargin < 5, tol = 1e-7; end
if nargin < 6, maxit = 100000; end
n = size(Z, 1);  w = w0;  r = y - Z*w;  c = sum(Z.^2).'/n;
for iter = 1:maxit
    dmax = 0;
    for j = 1:numel(w)
        wj = w(j);
        rho = Z(:, j).'*r/n + c(j)*wj;                       % a j-edik változó „részleges” illesztése
        w(j) = sign(rho)*max(abs(rho) - lambda, 0)/c(j);     % lágy küszöbölés (soft thresholding)
        if w(j) ~= wj
            r = r - Z(:, j)*(w(j) - wj);  dmax = max(dmax, abs(w(j) - wj));
        end
    end
    if dmax < tol, break; end
end
end
