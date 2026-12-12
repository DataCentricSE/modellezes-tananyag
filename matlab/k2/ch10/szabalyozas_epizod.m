function [J, Tt, Tct, Q, s] = szabalyozas_epizod(Q, modszer, par, s, beall)
% SZABALYOZAS_EPIZOD  Egy 100 lépéses (50 perces) epizód a CSTR hőmérséklet-szabályozására.
%   A betáplálás hőmérséklete 25 lépésenként véletlenszerűen ugrik (350 +- 15 K).
%   modszer: 'nincs' (állandó Tc), 'P' (arányos szabályozó, par = Kp), 'PI' (par = [Kp Ki],
%   telítés elleni védelemmel), 'tanul' (Q-tanulás epszilon-mohó stratégiával,
%   par = [alfa gamma epszilon]), 'moho' (a megtanult Q mohó alkalmazása).
%   beall (elhagyható): az ágens felbontása – hatar: a T - Tsp eltérés sávhatárai;
%   zhatar: a mért zavarás (Tf - 350 K) sávhatárai (üres: a zavarás nem része az állapotnak);
%   akc: a választható Tc - 330 K értékek. Alapértelmezés: 7 hibasáv, 5 akció, zavarás nélkül.
%   Jutalom: -(T - Tsp)^2. J: az epizód átlagos négyzetes eltérése.
if nargin < 5, beall = struct('hatar', [-3 -1.5 -0.5 0.5 1.5 3], 'zhatar', [], 'akc', [-4 -2 0 2 4]); end
hatar = beall.hatar;  zh = beall.zhatar;  akc = beall.akc;  na = numel(akc);  nd = numel(zh) + 1;  Tsp = 344.1;
CA = 0.606;  T = Tsp;  [u, s] = pm_egyenletes(4, s);  Tf = 350 + 30*(u - 0.5);
Tt = zeros(100, 1);  Tct = zeros(100, 1);  I = 0;
allapot = @(T, Tf) sum(T - Tsp > hatar)*nd + sum(Tf - 350 > zh) + 1;
x = allapot(T, Tf(1));
for k = 1:100
    switch modszer
        case 'nincs', Tc = 330;
        case 'P', Tc = min(max(330 - par*(T - Tsp), 324), 336);
        case 'PI'
            e = T - Tsp;  I = I + par(2)*e;  Tc = 330 - par(1)*e - I;
            if Tc < 324 || Tc > 336, I = I - par(2)*e;  Tc = min(max(Tc, 324), 336); end   % telítésnél nem integrál
        otherwise
            [~, a] = max(Q(x, :));
            if strcmp(modszer, 'tanul')
                [v, s] = pm_egyenletes(2, s);
                if v(1) < par(3), a = min(floor(v(2)*na) + 1, na); end    % felfedezés
            end
            Tc = 330 + akc(a);
    end
    [CA, T] = cstr_dinamika(CA, T, 100, 1, Tf(ceil(k/25)), Tc, 0.025, 20);
    r = -(T - Tsp)^2;  xu = allapot(T, Tf(ceil(min(k + 1, 100)/25)));
    if strcmp(modszer, 'tanul')                                            % Q-tanulás frissítés
        Q(x, a) = Q(x, a) + par(1)*(r + par(2)*max(Q(xu, :)) - Q(x, a));
    end
    x = xu;  Tt(k) = T;  Tct(k) = Tc;
end
J = mean((Tt - Tsp).^2);
end
