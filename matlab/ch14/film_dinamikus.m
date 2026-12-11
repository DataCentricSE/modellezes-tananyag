function [t, cF, prof] = film_dinamikus(p)
% FILM_DINAMIKUS  A film és a fázis főrészének instacionárius modellje, implicit sémával.
%   Film: dc/dt = D d2c/dx2, 0 < x < delta;  c(0) = c* (a felületen egyensúly),
%   c(delta) = cF (a film a főrésszel érintkezik); kezdetben c = 0.
%   Főrész (l = 1/omega vastag réteg): l dcF/dt = -D dc/dx |x=delta.
%   p: D [m2/s], delta [m], l [m], cs (c*) [mol/m3], n (filmcellák), dt [s], tveg [s].
%   Kimenet: t, cF(t), prof – a filmprofil (n+1 pont) minden időlépésben (sorok).
n = p.n;  dx = p.delta/n;  r = p.D*p.dt/dx^2;  nl = round(p.tveg/p.dt);
% ismeretlenek: c_1 ... c_(n-1) (film belső pontjai) és c_n = cF
A = zeros(n);  b0 = zeros(n, 1);
for i = 1:n-1
    A(i, i) = 1 + 2*r;
    if i > 1, A(i, i-1) = -r; end
    A(i, i+1) = -r;                                  % i = n-1-nél ez már a cF
end
A(1, :) = A(1, :);  b0(1) = r*p.cs;                  % c_0 = c* a felületen
q = p.D*p.dt/(p.l*dx);                               % a főrész mérlege (implicit)
A(n, n-1) = -q;  A(n, n) = 1 + q;
c = zeros(n, 1);  t = (0:nl).'*p.dt;  cF = zeros(nl+1, 1);  prof = zeros(nl+1, n+1);
prof(1, :) = [p.cs, c.'];
for k = 1:nl
    c = A\(c + b0);
    cF(k+1) = c(n);  prof(k+1, :) = [p.cs, c.'];
end
end
