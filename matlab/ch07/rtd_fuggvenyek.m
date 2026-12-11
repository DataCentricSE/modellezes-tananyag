function R = rtd_fuggvenyek(t, c)
% RTD_FUGGVENYEK  Tartózkodásiidő-függvények és momentumok impulzusválaszból.
%   R = rtd_fuggvenyek(t, c) – t, c oszlopvektorok (mért kilépő koncentráció).
%   R.A: a görbe alatti terület (= q/B), R.E, R.F, R.I, R.Lambda: az eloszlás-
%   sűrűség, az eloszlásfüggvény, a koreloszlás és az intenzitásfüggvény;
%   R.tm: átlagos tartózkodási idő, R.s2: szórásnégyzet (trapézszabállyal).
t = t(:);  c = c(:);
R.A = trapz(t, c);
R.E = c/R.A;
R.F = cumtrapz(t, R.E);
R.F = R.F/R.F(end);                      % numerikusan pontosan 1-re zárjuk
R.tm = trapz(t, t.*R.E);
R.s2 = trapz(t, (t - R.tm).^2.*R.E);
R.I = (1 - R.F)/R.tm;
R.Lambda = R.E./max(1 - R.F, eps);
R.Lambda(R.F > 0.99) = NaN;              % a farokban a hányados értelmetlen
end
