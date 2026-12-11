function [t, cF, j0] = film_reakcio_dinamikus(p)
% FILM_REAKCIO_DINAMIKUS  Film + főrész instacionárius modellje elsőrendű reakcióval.
%   dc/dt = D d2c/dx2 - k c a filmben; c(0) = c*; l dcF/dt = -D dc/dx|delta - l k cF.
%   Implicit (visszafelé vett) időléptetés; kezdetben c = 0 mindenhol.
%   p: D, k, delta, l (= 1/omega), cs, n (filmcellák), dt, tveg.
%   Kimenet: t, cF(t), j0(t) – a határfelületen belépő áramsűrűség [mol/(m2 s)].
n = p.n;  dx = p.delta/n;  r = p.D*p.dt/dx^2;  kd = p.k*p.dt;  nl = round(p.tveg/p.dt);
A = zeros(n);  b0 = zeros(n, 1);
for i = 1:n-1
    A(i, i) = 1 + 2*r + kd;
    if i > 1, A(i, i-1) = -r; end
    A(i, i+1) = -r;
end
b0(1) = r*p.cs;
q = p.D*p.dt/(p.l*dx);
A(n, n-1) = -q;  A(n, n) = 1 + q + kd;
A = sparse(A);
c = zeros(n, 1);  t = (0:nl).'*p.dt;  cF = zeros(nl+1, 1);  j0 = zeros(nl+1, 1);
j0(1) = NaN;                                       % t = 0-ban az áram végtelen
for k = 1:nl
    c = A\(c + b0);
    cF(k+1) = c(n);  j0(k+1) = p.D*(3*p.cs - 4*c(1) + c(2))/(2*dx);   % másodrendű differencia
end
end
