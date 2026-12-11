function [x, c, tk, j] = diffreak_explicit(p, L, N, dt, tveg, tment)
% DIFFREAK_EXPLICIT  dc/dt = D d2c/dx2 - k c^2 félvégtelen közegben, explicit (FTCS) sémával.
%   c(0,t) = c0, dc/dx(L,t) = 0 (a távoli határon nincs áram), c(x,0) = 0.
%   p: struct D [m2/s], k [m3/(kmol s)], c0 [kmol/m3];  L [m], N rácsköz, dt [s].
%   tment: a profil mentésének időpontjai.  Kimenet: x, c (oszlopok = tment),
%   tk, j – a felületi áramsűrűség minden lépésben [kmol/(m2 s)].
dx = L/N;  x = (0:N).'*dx;  r = p.D*dt/dx^2;
ci = zeros(N + 1, 1);  ci(1) = p.c0;
nl = ceil(tveg/dt - 1e-9);  dt = tveg/nl;  r = p.D*dt/dx^2;   % dt <= a megadott érték
tk = (0:nl).'*dt;  j = zeros(nl + 1, 1);
c = zeros(N + 1, numel(tment));  m = 1;
j(1) = NaN;                                          % t = 0-ban a fluxus végtelen
for n = 1:nl
    cj = [ci(3:end); ci(end-1)];                     % jobb szomszéd (tükrözés x = L-nél)
    ci(2:end) = ci(2:end) + r*(ci(1:end-1) - 2*ci(2:end) + cj) - dt*p.k*ci(2:end).^2;
    j(n+1) = -p.D*(-3*ci(1) + 4*ci(2) - ci(3))/(2*dx);   % másodrendű egyoldali differencia
    while m <= numel(tment) && abs(tk(n+1) - tment(m)) < dt/2
        c(:, m) = ci;  m = m + 1;
    end
end
end
