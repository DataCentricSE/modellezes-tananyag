function Xb = konverzio_szemcse(t, tau, rezsim)
% KONVERZIO_SZEMCSE  Egy szemcse konverziója a kifogyó mag modellben (állandó méret).
%   t – idő (vektor), tau – a teljes átalakulás ideje, rezsim: 'film', 'hamu' vagy 'reakcio'.
%   film:    t/tau = X;   hamu: t/tau = 1 - 3(1-X)^(2/3) + 2(1-X);   reakció: t/tau = 1 - (1-X)^(1/3)
th = min(t./tau, 1);
switch rezsim
    case 'film'
        Xb = th;
    case 'reakcio'
        Xb = 1 - (1 - th).^3;
    case 'hamu'
        % 1 - 3y^2 + 2y^3 = t/tau, y = (1-X)^(1/3) a [0, 1] intervallumban: vektoros felezés
        lo = zeros(size(th));  hi = ones(size(th));
        for k = 1:60
            y = (lo + hi)/2;  g = 1 - 3*y.^2 + 2*y.^3 - th;   % g csökkenő y-ban
            lo(g > 0) = y(g > 0);  hi(g <= 0) = y(g <= 0);
        end
        Xb = 1 - ((lo + hi)/2).^3;
    otherwise
        error('ismeretlen rezsim: %s', rezsim);
end
end
