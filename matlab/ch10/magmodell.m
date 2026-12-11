function t = magmodell(X, tau)
% MAGMODELL  A kifogyó mag modell (Yagi–Kunii) idő–konverzió összefüggése gömbre.
%   t = magmodell(X, tau) – X: a szilárd reagens konverziója (vektor),
%   tau = [tau_film, tau_hamu, tau_reakcio]: a teljes átalakulás ideje az egyes
%   ellenállásoknál külön-külön. Az ellenállások sorosan kapcsolódnak, ezért az
%   idők összeadódnak:
%     film:    t/tau = X
%     hamu:    t/tau = 1 - 3(1 - X)^(2/3) + 2(1 - X)
%     reakció: t/tau = 1 - (1 - X)^(1/3)
X = X(:);
t = [tau(1)*X, tau(2)*(1 - 3*(1 - X).^(2/3) + 2*(1 - X)), tau(3)*(1 - (1 - X).^(1/3))];
t = [t, sum(t, 2)];
end
