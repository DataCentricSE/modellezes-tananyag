function [x, k, hist] = direkt_iteracio(g, x0, tol, kmax)
% DIREKT_ITERACIO  x_{k+1} = g(x_k) fixpont-iteráció |x_{k+1}-x_k| < tol-ig.
x = x0;  hist = x0;
for k = 1:kmax
    xn = g(x);  hist(end+1) = xn; %#ok<AGROW>
    if abs(xn - x) < tol, x = xn; return, end
    x = xn;
end
end
