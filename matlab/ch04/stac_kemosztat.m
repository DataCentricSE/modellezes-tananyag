function [Xs, Ss] = stac_kemosztat(p)
% STAC_KEMOSZTAT  A kemosztát összes stacionárius állapota.
%   A kimosódott állapot (X = 0, S = Sbe) mindig megoldás; a többit a
%   mu(S) = D egyenlet gyökei adják, X = Y (Sbe - S).
S = linspace(1e-6, p.Sbe, 40001);
g = arrayfun(p.mu, S) - p.D;
i = find(sign(g(1:end-1)) ~= sign(g(2:end)));
Ss = p.Sbe;  Xs = 0;
for k = i
    s = fzero(@(x) p.mu(x) - p.D, [S(k) S(k+1)]);
    Ss(end+1) = s;  Xs(end+1) = p.Y*(p.Sbe - s); %#ok<AGROW>
end
end
