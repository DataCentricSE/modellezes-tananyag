function [r, c] = gomb_fd(R, kr, D, cs, n)
% GOMB_FD  Stacionárius diffúzió + elsőrendű reakció gömbben, véges differenciákkal.
%   D*(1/r^2)*d/dr(r^2 dc/dr) = kr*c,  c(R) = cs,  dc/dr(0) = 0.
%   kr = k*rho_s [1/s]; n: belső rácspontok száma. Kimenet: r, c (oszlopvektorok).
h = R/n;  r = (0:n).'*h;
A = sparse(n+1, n+1);  b = zeros(n+1, 1);
A(1,1) = -6*D/h^2 - kr;  A(1,2) = 6*D/h^2;       % r = 0: L'Hospital-szabállyal 3*c''
for i = 2:n
    rp = r(i) + h/2;  rm = r(i) - h/2;
    A(i,i-1) = D*rm^2/(r(i)^2*h^2);
    A(i,i+1) = D*rp^2/(r(i)^2*h^2);
    A(i,i)   = -A(i,i-1) - A(i,i+1) - kr;
end
A(n+1,n+1) = 1;  b(n+1) = cs;
c = A\b;
end
