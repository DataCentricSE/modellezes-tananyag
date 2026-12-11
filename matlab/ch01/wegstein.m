function [x, nfun, hist] = wegstein(g, x0, tol, kmax)
% WEGSTEIN  Gyorsított fixpont-iteráció: a g függvény meredekségét (s) az
% utolsó két pontból becsüli, és x_{k+1} = q*x_k + (1-q)*g(x_k), q = s/(s-1).
x1 = x0;  g1 = g(x1);  x2 = g1;  nfun = 1;  hist = [x1 x2];
for k = 1:kmax
    g2 = g(x2);  nfun = nfun + 1;
    s  = (g2 - g1)/(x2 - x1);         % a g meredekségének becslése
    q  = s/(s - 1);
    x3 = q*x2 + (1 - q)*g2;           % gyorsított lépés
    hist(end+1) = x3; %#ok<AGROW>
    if abs(x3 - x2) < tol, x = x3; return, end
    x1 = x2;  g1 = g2;  x2 = x3;
end
x = x3;
end
