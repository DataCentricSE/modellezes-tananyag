function c0ki = max_kevert(rfun, Efun, Sfun, cbe, L)
% MAX_KEVERT  Zwietering maximális mikrokeveredési modellje.
%   dc/dlambda = -r(c) + Lambda(lambda)*(c - cbe),  Lambda = E/(1 - F),
%   ahol lambda a hátralévő (várható) tartózkodási idő; a megoldást lambda = L-től
%   (ahol dc/dlambda = 0) visszafelé integráljuk lambda = 0-ig: c_ki = c(0).
%   rfun: a képződési sebesség (fogyásra negatív), pl. @(c) -k*c.^2;
%   Efun: az eloszlássűrűség, Sfun = 1 - F (a túlélési függvény, közvetlenül megadva,
%   hogy nagy lambda-nál ne legyen kivonási hiba).
Lam = @(l) Efun(l)./Sfun(l);
cL = fzero(@(c) -rfun(c) + Lam(L)*(c - cbe), [0 cbe]);     % kezdőérték a "végtelenben"
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
[~, c] = ode45(@(l, c) -rfun(c) + Lam(l)*(c - cbe), [L 0], cL, opts);
c0ki = c(end);
end
