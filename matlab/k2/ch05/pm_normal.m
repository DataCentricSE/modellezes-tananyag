function [z, s] = pm_normal(n, s)
% PM_NORMAL  n darab standard normális eloszlású szám Box–Muller-transzformációval
%   a Park–Miller-féle egyenletes sorozatból (determinisztikus „véletlen” zaj).
m = ceil(n/2);  [u, s] = pm_egyenletes(2*m, s);
u1 = u(1:2:end);  u2 = u(2:2:end);  r = sqrt(-2*log(u1));
z = zeros(2*m, 1);  z(1:2:end) = r.*cos(2*pi*u2);  z(2:2:end) = r.*sin(2*pi*u2);
z = z(1:n);
end
