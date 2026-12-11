function [c, cv] = jelzoanyag_mc(c, g, omega_tip, mentes)
% JELZOANYAG_MC  Eseményvezérelt Monte-Carlo szimuláció: jelzőanyag elkeveredése
% diszperz elemek ütközése (koaleszcencia–rediszperzió) révén.
%   c: az elemek kezdeti koncentrációja (N x 1), g: az események (ütközések) száma,
%   omega_tip: 'teljes' (teljes kiegyenlítődés) vagy 'veletlen' (omega ~ U(0,1)),
%   mentes: azoknak az eseményszámoknak a listája, ahol a variációs együtthatót elmentjük.
%   Ütközéskor két véletlen elem a közös átlag felé omega hányaddal közelít:
%   c1' = c1 + omega*(cm - c1),  c2' = c2 + omega*(cm - c2).  A mennyiség megmarad.
N = numel(c);  cv = zeros(numel(mentes), 1);  m = 1;
for e = 1:g
    ij = randperm(N, 2);
    if strcmp(omega_tip, 'teljes'), om = 1; else, om = rand; end
    cm = mean(c(ij));
    c(ij) = c(ij) + om*(cm - c(ij));
    while m <= numel(mentes) && mentes(m) == e
        cv(m) = std(c)/mean(c);  m = m + 1;
    end
end
end
