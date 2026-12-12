function [V, pol, Qsa] = katalizator_mdp(gamma, kmax, strategia)
% KATALIZATOR_MDP  Katalizátorregenerálás ütemezése mint Markov-döntési folyamat.
%   Állapot: a katalizátor aktivitási szintje (1: friss ... 4: kimerült); akció: 1 = üzemel,
%   2 = regenerál. Üzemelve a napi fedezet 10*akt(s) [ezer EUR], és a katalizátor 0,3
%   valószínűséggel egy szinttel romlik; a regenerálás 12 ezer EUR-ba kerül (költség és
%   kieső termelés), utána a katalizátor friss.
%   strategia elhagyva: értékiteráció (optimális V és stratégia); megadva (4 elemű
%   vektor 1/2 értékekkel): az adott stratégia kiértékelése.
akt = [1 0.8 0.55 0.3];  p = 0.3;  V = zeros(4, 1);  Qsa = zeros(4, 2);
for k = 1:kmax
    for st = 1:4
        Qsa(st, 1) = 10*akt(st) + gamma*((1 - p)*V(st) + p*V(min(st + 1, 4)));
        Qsa(st, 2) = -12 + gamma*V(1);
    end
    if nargin < 3, V = max(Qsa, [], 2); else, V = Qsa(sub2ind([4 2], (1:4).', strategia(:))); end
end
[~, pol] = max(Qsa, [], 2);
end
