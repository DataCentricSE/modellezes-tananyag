function n = logisztikus(alfa, n0, N)
% LOGISZTIKUS  A logisztikus leképezés n(k+1) = alfa*n(k)*(1 - n(k)) iterálása.
%   n = logisztikus(alfa, n0, N) – az n(1) = n0, ..., n(N+1) sorozat (oszlopvektor).
n = zeros(N + 1, 1);  n(1) = n0;
for k = 1:N
    n(k+1) = alfa*n(k)*(1 - n(k));
end
end
