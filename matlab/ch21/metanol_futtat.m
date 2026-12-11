function [xi, F] = metanol_futtat(F0, T, P, W, xi)
% METANOL_FUTTAT  A csőreaktor integrálása merev megoldóval (ode15s; ha nem érhető el: ode23s).
if nargin < 5, xi = [0 1]; end
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-6);
f = @(x, y) metanol_reaktor(x, y, T, P, W);
try
    [xi, F] = ode15s(f, xi, F0(:), opt);
catch
    [xi, F] = ode23s(f, xi, F0(:), opt);
end
end
