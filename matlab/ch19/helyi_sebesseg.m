function [J, eta, cOS, reszek] = helyi_sebesseg(cLO, cA, p)
% HELYI_SEBESSEG  Az O2 fogyasztási sebessége az ágy egységnyi térfogatában [mol/(m3 s)].
%   Soros ellenállás: folyadék–szilárd átadás és reakció a pórusos szemcsében (gömb, elsőrendű O2-ben).
%   A pszeudo-elsőrendű állandó az A koncentrációjától függ (LHHW): kv = k cA/(1 + K cA).
kv = p.k*cA./(1 + p.K*cA);                     % 1/s, katalizátortérfogatra
phi = max(p.R*sqrt(kv/p.De), 1e-6);            % Thiele-modulus (gömb); 0-nál eta = 1
eta = hatasossag(phi, 'gomb');
kr = p.epsS*eta.*kv;                           % 1/s, ágytérfogatra
cOS = p.bSaS*cLO./(p.bSaS + kr);               % a szemcse felületén
J = kr.*cOS;
reszek = [1/p.bSaS, 1./kr];                    % ellenállások [s]
end
