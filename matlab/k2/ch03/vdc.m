function u = vdc(n, b)
% VDC  Az első n van der Corput-szám b alapon: determinisztikus, egyenletesen kitöltő
%   „véletlen” sorozat [0,1)-ben (a MATLAB- és a Python-változat azonos hiányzási mintát kap).
u = zeros(n, 1);
for i = 1:n
    f = 1;  r = 0;  k = i;
    while k > 0, f = f/b;  r = r + f*mod(k, b);  k = floor(k/b); end
    u(i) = r;
end
end
