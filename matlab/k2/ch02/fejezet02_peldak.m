%% II. kötet, 2. fejezet – Feltáró adatelemzés (EDA)
% Futtatás a matlab/k2/ch02 mappából:  >> fejezet02_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'));
adat = fullfile('..', '..', '..', 'adatok');

%% 2.1. példa – egyváltozós, nemgrafikus elemzés: a desztillációs torony adatai
% <<pelda1>>
D = readtable(fullfile(adat, 'distillation-tower.csv'));
fprintf('%d minta, %d változó (+ dátum)\n', height(D), width(D) - 1);
valt = {'Temp1', 'FlowC1', 'PressureC1', 'OC1', 'FlowC3', 'VapourPressure'};
X = D{:, valt};
T = leiro_stat(X, valt);
fprintf('%-15s %7s %7s %6s %5s %6s %7s %7s %7s %7s\n', 'változó', 'átlag', 'medián', 'szórás', 'CV%', ...
    'ferd.', 'min', 'Q1', 'Q3', 'max');
for i = 1:numel(valt)
    fprintf('%-15s %7.2f %7.2f %6.2f %5.1f %6.2f %7.2f %7.2f %7.2f %7.2f\n', valt{i}, T{i, :});
end
% <<pelda1_vege>>

%% 2.2. példa – egyváltozós, grafikus elemzés és kívülállók (1,5 IQR szabály)
% <<pelda2>>
y = D.VapourPressure;
IQR = T{'VapourPressure', 'Q3'} - T{'VapourPressure', 'Q1'};
ah = T{'VapourPressure', 'Q1'} - 1.5*IQR;  fh = T{'VapourPressure', 'Q3'} + 1.5*IQR;
ki = y < ah | y > fh;
fprintf('VapourPressure: IQR = %.2f, határok [%.2f, %.2f]\n  kívülálló: %d minta (%s)\n', IQR, ah, fh, ...
    sum(ki), sprintf('%.1f ', sort(y(ki), 'descend')));
Xall = D{:, 2:end};  nk = 0;
for j = 1:size(Xall, 2)
    Tj = leiro_stat(Xall(:, j), {'v'});  I = Tj.Q3 - Tj.Q1;
    nk = nk + any(Xall(:, j) < Tj.Q1 - 1.5*I | Xall(:, j) > Tj.Q3 + 1.5*I);
end
fprintf('legalább egy kívülállót tartalmazó változók: %d / %d\n', nk, size(Xall, 2));
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1, 3, 1); histogram(y, 20); xlabel('VapourPressure'); ylabel('gyakoriság'); title('hisztogram')
subplot(1, 3, 2); boxplot(y); ylabel('VapourPressure'); title('dobozdiagram')
subplot(1, 3, 3); n = numel(y); zq = sqrt(2)*erfinv(2*(((1:n).' - 0.5)/n) - 1);
plot(zq, sort(y), 'o', 'MarkerSize', 3); hold on; plot(zq, mean(y) + std(y)*zq, 'r-'); grid on
xlabel('standard normális kvantilis'); ylabel('mintakvantilis'); title('QN-ábra')
abra_mentes(f1, 'k2_ch02_egyvaltozos', [16 6]);

%% 2.3. példa – többváltozós elemzés: korreláció a célváltozóval
% <<pelda3>>
nevek = D.Properties.VariableNames(2:end);
R = corrcoef(Xall);
r = R(1:end-1, end);  [~, idx] = sort(abs(r), 'descend');
fprintf('a VapourPressure-rel legerősebben korreláló változók:\n');
for i = 1:6, fprintf('  %-13s r = %+.3f\n', nevek{idx(i)}, r(idx(i))); end
fprintf('legerősebb korreláció két bemenet között: ');
Rb = R(1:end-1, 1:end-1) - eye(numel(nevek) - 1);  [rm, im] = max(abs(Rb(:)));  [a, b] = ind2sub(size(Rb), im);
if a > b, [a, b] = deal(b, a); end
fprintf('%s -- %s, r = %+.4f\n', nevek{a}, nevek{b}, Rb(a, b));
fprintf('|r| > 0.9 bemenetpárok száma: %d\n', sum(abs(Rb(:)) > 0.9)/2);
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
imagesc(R, [-1 1]); colormap(parula); colorbar; axis square
set(gca, 'XTick', 1:numel(nevek), 'XTickLabel', nevek, 'YTick', 1:numel(nevek), 'YTickLabel', nevek, ...
    'FontSize', 6, 'XTickLabelRotation', 90)
title('korrelációs mátrix')
abra_mentes(f2, 'k2_ch02_korrelacio', [12 11]);
f3 = figure('Visible', 'off');
v3 = [nevek(idx(1:3)), {'VapourPressure'}];  M = D{:, v3};
for i = 1:4, for j = 1:4
    subplot(4, 4, (i - 1)*4 + j)
    if i == j, histogram(M(:, i), 15); else, plot(M(:, j), M(:, i), '.', 'MarkerSize', 4); end
    if i == 4, xlabel(v3{j}, 'FontSize', 7); end
    if j == 1, ylabel(v3{i}, 'FontSize', 7); end
    set(gca, 'FontSize', 6)
end, end
abra_mentes(f3, 'k2_ch02_parok', [15 13]);

%% 2.4. példa – idősor-jellegű adat: a debutanizer
% <<pelda4>>
B = readmatrix(fullfile(adat, 'debutanizer.csv'));     % u1..u7, y (az eredeti debutanizer_data.txt CSV-változata)
fprintf('debutanizer: %d minta, %d változó\n', size(B));
rb = corrcoef(B);  fprintf('korreláció y-nal: %s\n', sprintf('%+.3f ', rb(1:7, 8)));
yb = B(:, 8) - mean(B(:, 8));  ac = zeros(1, 6);  lag = [1 5 10 20 50 100];
for k = 1:6, ac(k) = sum(yb(1:end-lag(k)).*yb(1+lag(k):end))/sum(yb.^2); end
fprintf('y autokorrelációja, k = %s: %s\n', mat2str(lag), sprintf('%.3f ', ac));
% <<pelda4_vege>>
f4 = figure('Visible', 'off');  lg = 0:150;  acf = zeros(size(lg));
for k = lg, acf(k + 1) = sum(yb(1:end-k).*yb(1+k:end))/sum(yb.^2); end
subplot(2, 2, 1); plot(B(:, 8), 'k-'); grid on; xlabel('minta'); ylabel('y (butántartalom)'); xlim([0 size(B, 1)])
subplot(2, 2, 3); plot(B(:, 5), 'b-'); grid on; xlabel('minta'); ylabel('u_5 (6. tányér hőm.)'); xlim([0 size(B, 1)])
subplot(2, 2, 2); plot(lg, acf, 'k-', 'LineWidth', 1.2); grid on; xlabel('késleltetés k'); ylabel('y autokorrelációja')
subplot(2, 2, 4); plot(B(:, 5), B(:, 8), '.', 'MarkerSize', 3); grid on; xlabel('u_5'); ylabel('y')
abra_mentes(f4, 'k2_ch02_debutanizer', [16 9]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
x = [10 12 14 15 17 18 18 24];
fprintf('2.1: átlag %.2f, szórás (n-1) %.4f, (n) %.4f, medián %.1f, módusz %d\n', mean(x), std(x), std(x, 1), median(x), mode(x));
Tb = leiro_stat(B, {'u1','u2','u3','u4','u5','u6','u7','y'});
fprintf('2.2: debutanizer y: átlag %.4f, medián %.4f, ferdeség %.3f, Q1 %.4f, Q3 %.4f\n', Tb{'y', {'atlag','median','ferdeseg','Q1','Q3'}});
fh2 = Tb{'y', 'Q3'} + 1.5*(Tb{'y', 'Q3'} - Tb{'y', 'Q1'});
fprintf('     felső határ (Q3 + 1,5 IQR) %.4f, fölötte %d minta\n', fh2, sum(B(:, 8) > fh2));
Rk = R(end, 1:end-1);  [~, j] = max(abs(Rk));
fprintf('2.3: legerősebben korreláló bemenet: %s; ennek CV-je: %.2f %%\n', nevek{j}, 100*std(Xall(:, j))/mean(Xall(:, j)));
fprintf('2.4: VapourPressure -- InvTemp3: Pearson %.4f, Spearman %.4f\n     VapourPressure -- OC1:      Pearson %.4f, Spearman %.4f\n', ...
    corr_(D.VapourPressure, D.InvTemp3), corr_(tiedrank_(D.VapourPressure), tiedrank_(D.InvTemp3)), ...
    corr_(D.VapourPressure, D.OC1), corr_(tiedrank_(D.VapourPressure), tiedrank_(D.OC1)));
g = mean(D.FlowC1(2:end)./D.FlowC1(1:end-1));  gg = exp(mean(log(D.FlowC1(2:end)./D.FlowC1(1:end-1))));
fprintf('2.5: FlowC1 egymást követő arányai: számtani átlag %.5f, mértani közép %.5f\n', g, gg);
