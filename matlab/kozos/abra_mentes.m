function abra_mentes(fig, nev, meret)
% ABRA_MENTES  Ábra mentése a könyv ábramappájába (konyv/abrak/<nev>.pdf).
%   abra_mentes(fig, 'ch03_alapeset', [16 9])  – méret cm-ben (szélesség, magasság).
%   MATLAB-ban exportgraphics (vektoros), Octave-ban print -dpdf.
if nargin < 3, meret = [16 9]; end
if ~isempty(getenv('ABRA_NE_MENTSE'))   % pl. a GitHub-ellenőrzés: a könyv ábráit nem írja felül
    fprintf('ábra nem mentve (ABRA_NE_MENTSE): %s\n', nev); return
end
gyoker = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % a repó gyökere
mappa = fullfile(gyoker, 'konyv', 'abrak');
if ~exist(mappa, 'dir'), mkdir(mappa); end
fajl = fullfile(mappa, [nev '.pdf']);
set(fig, 'Units', 'centimeters');
pos = get(fig, 'Position'); set(fig, 'Position', [pos(1:2) meret]);
if exist('OCTAVE_VERSION', 'builtin')
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', meret, 'PaperPosition', [0 0 meret]);
    print(fig, fajl, '-dpdfcairo');
else
    exportgraphics(fig, fajl, 'ContentType', 'vector');
end
fprintf('ábra mentve: %s\n', fajl);
end
