function [beta, Sh, Re, v] = atadasi_tenyezo_szemcse(r, p)
% ATADASI_TENYEZO_SZEMCSE  Szilárd–folyadék anyagátadási tényező gömb alakú szemcsére.
%   Sh = 2 + C Re^(1/2) Sc^(1/3), Re = 2 r v rhoF/mu, v a Stokes-féle ülepedési sebesség,
%   beta = Sh D/(2 r).  r lehet vektor [m].
v = 2*r.^2*p.g*(p.rhosz - p.rhoF)/(9*p.mu);
Re = 2*r.*v*p.rhoF/p.mu;
Sc = p.mu/(p.rhoF*p.D);
Sh = 2 + p.C*sqrt(Re)*Sc^(1/3);
beta = Sh*p.D./(2*r);
end
