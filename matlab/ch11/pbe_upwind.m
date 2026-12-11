function [n, t] = pbe_upwind(n, p)
% PBE_UPWIND  Egydimenziós populációs mérleg méretnövekedéssel, első rendű upwind sémával.
%   dn/dt + G dn/dL = (n_be - n)/tau,  n(0, t) = B0/G  (a nukleációs áram a méret-
%   tengely elején). n: a kezdeti eloszlás a rácsközéppontokban; p: G, B0, dL, dt,
%   tveg, tau (Inf: szakaszos), nbe (a betáplált eloszlás, alapesetben 0).
%   A séma stabil, ha G*dt/dL <= 1 (Courant-feltétel).
C = p.G*p.dt/p.dL;
if C > 1, error('Courant-szám > 1: instabil'); end
if ~isfield(p, 'nbe'), p.nbe = 0; end
ns = round(p.tveg/p.dt);
for k = 1:ns
    nbal = [p.B0/p.G; n(1:end-1)];               % beáramlás balról (L = 0-ban nukleáció)
    n = n - C*(n - nbal) + p.dt*(p.nbe - n)/p.tau;
end
t = ns*p.dt;
end
