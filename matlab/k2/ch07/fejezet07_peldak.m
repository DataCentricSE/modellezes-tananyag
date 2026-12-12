%% II. kötet, 7. fejezet – Klaszterezés
% Futtatás a matlab/k2/ch07 mappából:  >> fejezet07_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch05'));   % cstr_stac, pm_normal, pm_egyenletes
adat = fullfile('..', '..', '..', 'adatok');

%% Adatok: a CSTR három üzemmódja (termékfajtája) és az átállások
s = 2025;  X = [];  cimke = [];
uzem = [80 324; 100 331; 120 338];                 % [F (L/min), Tc (K)] üzemmódonként
for j = 1:3, [Xj, s] = cstr_uzemmod(150, uzem(j, 1), uzem(j, 2), s);  X = [X; Xj];  cimke = [cimke; j*ones(150, 1)]; end %#ok<AGROW>
[u, s] = pm_egyenletes(30, s);                     % 30 átállási minta a két szélső üzemmód között
for i = 1:30
    [Xj, s] = cstr_uzemmod(1, 80 + 40*u(i), 324 + 14*u(i), s);  X = [X; Xj];  cimke = [cimke; 4]; %#ok<AGROW>
end
Z = (X - mean(X))./std(X);  n = size(Z, 1);

%% 7.1. példa – k-közép klaszterezés: hány üzemmód van?
% <<pelda1>>
W = zeros(6, 1);  S = zeros(6, 1);
fprintf('%-3s %9s %6s %9s   klaszterméretek\n', 'k', 'WCSS', 'lépés', 'sziluett');
for k = 2:6
    [l, C, W(k), it] = kmeans_(Z, init_pc1(Z, k));  S(k) = sziluett(Z, l);
    fprintf('%-3d %9.1f %6d %9.3f   %s\n', k, W(k), it, S(k), sprintf('%d ', accumarray(l, 1).'));
end
[l3, C3] = kmeans_(Z, init_pc1(Z, 3));
K = accumarray([cimke l3], 1, [4 3]);
fprintf('valódi üzemmód (sor: 1-3 és átállás) - klaszter (oszlop):\n');
for j = 1:4, fprintf('  %s\n', sprintf('%5d', K(j, :))); end
Cv = C3.*std(X) + mean(X);                         % középpontok eredeti egységekben
fprintf('középpontok: F [L/min], Tc [K], T [K], cA [mol/L]:\n');
for j = 1:3, fprintf('  %7.1f %7.1f %7.1f %7.3f\n', Cv(j, [1 4 5 6])); end
% <<pelda1_vege>>

%% 7.2. példa – sűrűségalapú klaszterezés (DBSCAN) és a zajpontok
% <<pelda2>>
D = zeros(n);  for i = 1:n, D(:, i) = sqrt(sum((Z - Z(i, :)).^2, 2)); end
dk = sort(D);  d5 = dk(5, :);                      % az 5. legközelebbi pont távolsága (önmagát is számolva)
fprintf('az 5. szomszéd távolságának kvantilisei (50, 90, 95 %%): %s\n', sprintf('%.3f ', kvantilis(d5, [0.5 0.9 0.95])));
for e = [0.6 0.7 0.8 0.9 1.0 1.2]
    [ld, mg] = dbscan_(Z, e, 5);
    fprintf('eps = %.1f: %d klaszter, %3d zajpont, méretek: %s\n', e, max(ld), sum(ld == 0), ...
        sprintf('%d ', accumarray(ld(ld > 0), 1).'));
end
[ld, mg] = dbscan_(Z, 0.9, 5);
Kd = accumarray([cimke ld + 1], 1, [4 max(ld) + 1]);
fprintf('eps = 0,9: valódi üzemmód (sor) - zaj és klaszterek (oszlop):\n');
for j = 1:4, fprintf('  %s\n', sprintf('%5d', Kd(j, :))); end
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
[~, ~, V] = svd(Z - mean(Z), 'econ');  T2 = Z*V(:, 1:2);
subplot(1, 3, 1); scatter(T2(:, 1), T2(:, 2), 8, cimke, 'filled'); grid on; title('valódi üzemmód'); xlabel('PC1'); ylabel('PC2')
subplot(1, 3, 2); scatter(T2(:, 1), T2(:, 2), 8, l3, 'filled'); hold on
P3 = (C3 - mean(Z))*V(:, 1:2);  plot(P3(:, 1), P3(:, 2), 'k+', 'MarkerSize', 12, 'LineWidth', 2)
grid on; title('k-közép, k = 3'); xlabel('PC1')
subplot(1, 3, 3); scatter(T2(ld > 0, 1), T2(ld > 0, 2), 8, ld(ld > 0), 'filled'); hold on
plot(T2(ld == 0, 1), T2(ld == 0, 2), 'kx', 'MarkerSize', 5); grid on; title('DBSCAN (x: zaj)'); xlabel('PC1')
colormap(lines(4));
abra_mentes(f1, 'k2_ch07_uzemmodok', [17 6], 'image');
f2 = figure('Visible', 'off');
subplot(1, 2, 1); plot(2:6, W(2:6), 'bo-', 'LineWidth', 1.2); grid on; xlabel('k'); ylabel('WCSS'); title('könyökábra')
subplot(1, 2, 2); plot(2:6, S(2:6), 'rs-', 'LineWidth', 1.2); grid on; xlabel('k'); ylabel('átlagos sziluett')
abra_mentes(f2, 'k2_ch07_konyok', [13 5.5]);

%% 7.3. példa – hierarchikus klaszterezés: a desztillációs torony változócsoportjai
% <<pelda3>>
fd = fullfile(adat, 'distillation-tower.csv');
Dm = readmatrix(fd, 'NumHeaderLines', 1, 'Delimiter', ',');
fid = fopen(fd);  nevek = strsplit(fgetl(fid), ',');  fclose(fid);  nevek = nevek(2:end);
R = corrcoef(Dm(:, 2:end));  Dv = 1 - abs(R);      % távolság: 1 - |r|
L = aggl_klaszter(Dv, 'average');
fprintf('az utolsó öt összevonás magassága: %s\n', sprintf('%.3f ', L(end-4:end, 3)));
cv = aggl_vagas(L, 5);
for j = 1:5, fprintf('%d. csoport (%2d): %s\n', j, sum(cv == j), strjoin(nevek(cv == j), ', ')); end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
dendrogram_rajz(L, nevek);  ylabel('1 - |r| (átlagos kapcsolás)'); grid on
abra_mentes(f3, 'k2_ch07_dendrogram', [15 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
A = [0 1 2 5 6];  B = [0 2 3 4 5 7 9];
fprintf('7.1: Jaccard(A, B) = %d/%d = %.3f\n', numel(intersect(A, B)), numel(union(A, B)), numel(intersect(A, B))/numel(union(A, B)));
p101 = [1 0 1 0 0 0];  p102 = [1 0 1 0 1 0];  p103 = [1 1 0 0 0 0];   % rezgés-, csapágyhőmérséklet-riasztás, 4 vizsgálat (1 = jelzett)
db = @(a, b) sum(a ~= b)/sum(a | b);
fprintf('     aszimmetrikus bináris távolság: P-101 és P-102: %.2f, P-101 és P-103: %.2f, P-103 és P-102: %.2f\n', db(p101, p102), db(p101, p103), db(p103, p102));
x1 = [1 2 3];  x2 = [4 6 3];
fprintf('7.2: Manhattan %g, euklideszi %g, Minkowski (q = 3) %.4f, Csebisev %g, koszinusz-hasonlóság %.4f\n', sum(abs(x1 - x2)), ...
    norm(x1 - x2), sum(abs(x1 - x2).^3)^(1/3), max(abs(x1 - x2)), x1*x2.'/(norm(x1)*norm(x2)));
D5 = [0 .10 .90 .35 .80; .10 0 .30 .40 .50; .90 .30 0 .60 .70; .35 .40 .60 0 .20; .80 .50 .70 .20 0];
Ls = aggl_klaszter(D5, 'single');  Lc = aggl_klaszter(D5, 'complete');
fprintf('7.3: single: %s\n', sprintf('(%d,%d) %.2f; ', Ls.'));
fprintf('     complete: %s\n', sprintf('(%d,%d) %.2f; ', Lc.'));
[lm, ~, Wm] = kmeans_(Z, init_maximin(Z, 3));
fprintf('7.4: k = 3, legtávolabbi pont kezdés: WCSS = %.1f, méretek %s; PC1-kvantilis kezdés: WCSS = %.1f\n', Wm, ...
    sprintf('%d ', accumarray(lm, 1).'), W(3));
dn = Dm(:, 2:end-1);  Zd = (dn - mean(dn))./std(dn);  yd = Dm(:, end);
fprintf('7.5: torony, k-közép: ');
for k = 2:4
    lt = kmeans_(Zd, init_pc1(Zd, k));
    fprintf('k = %d: sziluett %.3f, gőznyomás-átlagok %s; ', k, sziluett(Zd, lt), sprintf('%.1f ', accumarray(lt, yd, [], @mean).'));
end
fprintf('\n');
