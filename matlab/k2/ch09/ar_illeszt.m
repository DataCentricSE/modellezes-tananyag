function [c, phi, sig2, A, yv] = ar_illeszt(y, p)
% AR_ILLESZT  AR(p) modell legkisebb négyzetekkel: y_t = c + phi_1 y_{t-1} + ... + phi_p y_{t-p} + e_t.
%   Visszaadja a konstanst, az együtthatókat, a maradék varianciáját, valamint a
%   regressziós mátrixot és a célvektort (a t = p+1..n tagokra).
y = y(:);  n = numel(y);  A = ones(n - p, 1);
for k = 1:p, A = [A, y(p + 1 - k:n - k)]; end %#ok<AGROW>
yv = y(p + 1:n);  b = A\yv;  c = b(1);  phi = b(2:end);  sig2 = mean((yv - A*b).^2);
end
