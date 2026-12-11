function [th, cAk, cBk, c] = curl_modell(p)
% CURL_MODELL  Koaleszcencia–rediszperzió (Curl-féle) Monte-Carlo modell TKE-ben.
%   A + B -> C, r = k cA cB. A tartályban p.N elem van; dt lépésenként N*dt/tau
%   véletlenszerűen kiválasztott elemet kicserélünk betáplált elemre, majd
%   I*N*dt/(2*tau) véletlen elempár koncentrációját kiegyenlítjük (minden elem
%   tau idő alatt átlagosan I-szer vesz részt koaleszcenciában), végül minden
%   elemben dt ideig (analitikusan) lejátszódik a reakció.
%   p: N, dt (tau egységben), thmax, I, Da (= k*cA0*tau), cA0, cB0 (a két
%      betáplált áram koncentrációja; az áramok térfogatárama egyenlő),
%      kulon (true: külön A- és B-betáplálás, false: előkevert betáplálás).
%   Kimenet: th (dimenziótlan idő), cAk, cBk (átlag a tartályban), c (N x 2 végállapot).
N = p.N;  dt = p.dt;  ns = round(p.thmax/dt);
k = p.Da/p.cA0;                          % tau = 1 egységben
c = zeros(N, 2);                         % kezdetben tiszta oldószer
nki = N*dt;  npar = p.I*N*dt/2;          % lépésenkénti csere- és párszám (várható érték)
th = (1:ns).'*dt;  cAk = zeros(ns, 1);  cBk = zeros(ns, 1);
tart = 0;  tarp = 0;                     % a tört részek átvitele a következő lépésre
for s = 1:ns
    % 1) kicserélés: kilép a kiválasztott elem, helyére betáplált elem lép
    tart = tart + nki;  m = floor(tart);  tart = tart - m;
    idx = randperm(N, m);
    if p.kulon
        felA = rand(m, 1) < 0.5;         % azonos térfogatáramú A- és B-betáplálás
        c(idx, :) = [p.cA0*felA, p.cB0*(~felA)];
    else                                 % a két áram előre összekeverve
        c(idx, :) = repmat([p.cA0, p.cB0]/2, m, 1);
    end
    % 2) koaleszcencia–rediszperzió véletlen párokon
    tarp = tarp + npar;  np_ = min(floor(tarp), floor(N/2));  tarp = tarp - np_;
    if np_ > 0
        q = randperm(N, 2*np_);  i1 = q(1:np_);  i2 = q(np_+1:end);
        kozep = (c(i1, :) + c(i2, :))/2;
        c(i1, :) = kozep;  c(i2, :) = kozep;
    end
    % 3) reakció dt ideig, analitikus megoldással (cA - cB állandó)
    c = reakcio_lepes(c, k, dt);
    cAk(s) = mean(c(:, 1));  cBk(s) = mean(c(:, 2));
end
end

function c = reakcio_lepes(c, k, dt)
a = c(:, 1);  b = c(:, 2);  d = a - b;
an = a./(1 + k*a*dt);                   % d = 0 eset
j = abs(d) > 1e-12;
an(j) = d(j).*a(j)./(a(j) - b(j).*exp(-k*d(j)*dt));
c = [an, an - d];
end
