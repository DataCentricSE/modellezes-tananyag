function J = monod_hiba(lth, D, Xm, Sm, Sbe)
% MONOD_HIBA  Legkisebb négyzetes célfüggvény a kemosztát paraméterbecsléséhez.
%   lth = log([mu_max Ks Y]) (a logaritmus biztosítja a pozitivitást);
%   a biomassza abszolút, a szubsztrát relatív (logaritmikus) hibával szerepel.
[X, S] = monod_stac(D, exp(lth), Sbe);
J = sum((X - Xm).^2) + sum((log(S) - log(Sm)).^2);
end
