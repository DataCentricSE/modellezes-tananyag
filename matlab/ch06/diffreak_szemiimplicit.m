function [x, ci, j] = diffreak_szemiimplicit(p, L, N, dt, tveg)
% DIFFREAK_SZEMIIMPLICIT  Ugyanaz a feladat, mint DIFFREAK_EXPLICIT, a diasor
% szemiimplicit sémájával: balról jobbra haladva a bal szomszéd új értékét használja
% (Saul'jev-típusú séma). A diffúziós rész minden dt mellett stabil.
dx = L/N;  x = (0:N).'*dx;
nl = ceil(tveg/dt - 1e-9);  dt = tveg/nl;  r = p.D*dt/dx^2;
ci = zeros(N + 1, 1);  ci(1) = p.c0;
for n = 1:nl
    for i = 2:N + 1
        if i <= N, jobb = ci(i+1); else, jobb = ci(N); end
        ci(i) = (ci(i) + r*(ci(i-1) + jobb) - dt*p.k*ci(i)^2)/(1 + 2*r);
    end
end
j = -p.D*(-3*ci(1) + 4*ci(2) - ci(3))/(2*dx);
end
