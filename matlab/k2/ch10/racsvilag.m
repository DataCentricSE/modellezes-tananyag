function [V, Vk] = racsvilag(modszer, kmax, gamma)
% RACSVILAG  A 4 x 4-es rácsvilág (két célállapottal: bal felső és jobb alsó sarok)
%   állapotértékei dinamikus programozással. Minden lépés jutalma -1; a négy akció
%   (fel, le, balra, jobbra) a rácson belül determinisztikus, a falnál helyben marad.
%   modszer: 'ertekeles' – a véletlen (1/4-1/4) stratégia értékelése;
%            'ertekiteracio' – értékiteráció (optimális értékfüggvény).
%   Vk: az első három iteráció értékei (4 x 4 x 3).
if nargin < 3, gamma = 1; end
V = zeros(4);  cel = false(4);  cel(1, 1) = true;  cel(4, 4) = true;
lep = [-1 0; 1 0; 0 -1; 0 1];  Vk = zeros(4, 4, 3);
for k = 1:kmax
    Vu = zeros(4);
    for i = 1:4, for j = 1:4
        if cel(i, j), continue; end
        q = zeros(4, 1);
        for a = 1:4
            ii = min(max(i + lep(a, 1), 1), 4);  jj = min(max(j + lep(a, 2), 1), 4);
            q(a) = -1 + gamma*V(ii, jj);
        end
        if strcmp(modszer, 'ertekeles'), Vu(i, j) = mean(q); else, Vu(i, j) = max(q); end
    end, end
    V = Vu;  if k <= 3, Vk(:, :, k) = V; end
end
end
