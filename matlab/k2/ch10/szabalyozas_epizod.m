function [J, Tt, Tct, Q, s] = szabalyozas_epizod(Q, modszer, par, s)
% SZABALYOZAS_EPIZOD  Egy 100 lépéses (50 perces) epizód a CSTR hőmérséklet-szabályozására.
%   A betáplálás hőmérséklete 25 lépésenként véletlenszerűen ugrik (350 +- 15 K).
%   modszer: 'nincs' (állandó Tc), 'P' (arányos szabályozó, par = Kp), 'tanul' (Q-tanulás
%   epszilon-mohó stratégiával, par = [alfa gamma epszilon]), 'moho' (a megtanult Q
%   mohó alkalmazása). Állapot: a hőmérséklet-eltérés sávja (7 sáv); akció: Tc = 330 + {-4,-2,0,2,4} K.
%   Jutalom: -(T - Tsp)^2. J: az epizód átlagos négyzetes eltérése.
hatar = [-3 -1.5 -0.5 0.5 1.5 3];  akc = [-4 -2 0 2 4];  Tsp = 344.1;
CA = 0.606;  T = Tsp;  [u, s] = pm_egyenletes(4, s);  Tf = 350 + 30*(u - 0.5);
Tt = zeros(100, 1);  Tct = zeros(100, 1);  allapot = @(T) sum(T - Tsp > hatar) + 1;
x = allapot(T);
for k = 1:100
    switch modszer
        case 'nincs', Tc = 330;
        case 'P', Tc = min(max(330 - par*(T - Tsp), 324), 336);
        otherwise
            [~, a] = max(Q(x, :));
            if strcmp(modszer, 'tanul')
                [v, s] = pm_egyenletes(2, s);
                if v(1) < par(3), a = min(floor(v(2)*5) + 1, 5); end    % felfedezés
            end
            Tc = 330 + akc(a);
    end
    [CA, T] = cstr_dinamika(CA, T, 100, 1, Tf(ceil(k/25)), Tc, 0.05, 10);
    r = -(T - Tsp)^2;  xu = allapot(T);
    if strcmp(modszer, 'tanul')                                            % Q-tanulás frissítés
        Q(x, a) = Q(x, a) + par(1)*(r + par(2)*max(Q(xu, :)) - Q(x, a));
    end
    x = xu;  Tt(k) = T;  Tct(k) = Tc;
end
J = mean((Tt - Tsp).^2);
end
