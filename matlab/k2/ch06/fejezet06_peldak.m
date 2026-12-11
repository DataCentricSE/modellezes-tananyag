%% II. kötet, 6. fejezet – Osztályozás
% Futtatás a matlab/k2/ch06 mappából:  >> fejezet06_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch04'), fullfile('..', 'ch05'));   % knn_szomszedok, pm_minta; cstr_adatok

%% 6.1. példa – logisztikus regresszió: megfelel-e a termék a specifikációnak?
% <<pelda1>>
s = 777;
[Xa, s] = cstr_adatok(500, '', s);  [Xb, s] = cstr_adatok(500, '', s);   % tanító- és tesztadatok
ya = double(Xa(:, 6) <= 0.6);  yb = double(Xb(:, 6) <= 0.6);            % jó termék: cA <= 0,6 mol/L
mu = mean(Xa(:, 1:4));  sd = std(Xa(:, 1:4));                            % bemenetek: F, cAf, Tf, Tc
Aa = [ones(500, 1) (Xa(:, 1:4) - mu)./sd];  Ab = [ones(500, 1) (Xb(:, 1:4) - mu)./sd];
b = logreg_irls(Aa, ya);
fprintf('jó termék aránya: tanító %.3f, teszt %.3f\n', mean(ya), mean(yb));
fprintf('b = %s (konstans, F, cAf, Tf, Tc; standardizált bemenetek)\n', sprintf('%+.3f ', b));
p = 1./(1 + exp(-Ab*b));  yh = p >= 0.5;
TP = sum(yh & yb == 1);  FP = sum(yh & yb == 0);  FN = sum(~yh & yb == 1);  TN = sum(~yh & yb == 0);
fprintf('keveredési mátrix (teszt): TP = %d, FP = %d, FN = %d, TN = %d\n', TP, FP, FN, TN);
fprintf('pontosság %.3f, precizitás %.3f, felidézés %.3f, F1 %.3f, specificitás %.3f\n', (TP + TN)/500, ...
    TP/(TP + FP), TP/(TP + FN), 2*TP/(2*TP + FP + FN), TN/(TN + FP));
[fpr, tpr, auc] = roc_auc(p, yb);  fprintf('AUC = %.4f\n', auc);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); z = Ab*b;  [zs, o] = sort(z);
plot(z(yb == 1), yb(yb == 1) + 0.02*pm_normal(sum(yb == 1), 1), 'g.', z(yb == 0), yb(yb == 0) + 0.02*pm_normal(sum(yb == 0), 2), 'r.')
hold on; plot(zs, 1./(1 + exp(-zs)), 'k-', 'LineWidth', 1.2); grid on
xlabel('z = b^T x'); ylabel('p(jó | x)'); title('logisztikus függvény'); xlim([-15 15])
subplot(1, 2, 2); plot(fpr, tpr, 'b-', [0 1], [0 1], 'k:', 'LineWidth', 1.2); grid on; axis square
xlabel('hamis pozitív arány (1 - specificitás)'); ylabel('valódi pozitív arány'); title(sprintf('ROC (AUC = %.3f)', auc))
abra_mentes(f1, 'k2_ch06_logreg', [15 6.5]);

%% 6.2. példa – hibadiagnosztika: öt osztály, öt osztályozó
% <<pelda2>>
osztaly = {'', 'hutes', 'szenzor', 'katalizator', 'betap'};
nev = {'normál', 'hűtés', 'szenzor', 'katalizátor', 'betáplálás'};  C = 5;
Xtr = [];  ytr = [];  Xte = [];  yte = [];
for c = 1:C, [X, s] = cstr_adatok(200, osztaly{c}, s);  Xtr = [Xtr; X];  ytr = [ytr; c*ones(200, 1)]; end %#ok<AGROW>
for c = 1:C, [X, s] = cstr_adatok(100, osztaly{c}, s);  Xte = [Xte; X];  yte = [yte; c*ones(100, 1)]; end %#ok<AGROW>
m = mean(Xtr);  sd = std(Xtr);  Ztr = (Xtr - m)./sd;  Zte = (Xte - m)./sd;
P = zeros(numel(yte), C);                          % 1) logisztikus regresszió, egy-a-többi ellen
for c = 1:C, bc = logreg_irls([ones(1000, 1) Ztr], double(ytr == c));  P(:, c) = 1./(1 + exp(-[ones(500, 1) Zte]*bc)); end
[~, c1] = max(P, [], 2);
mk = zeros(C, 7);  for c = 1:C, mk(c, :) = mean(Ztr(ytr == c, :)); end   % 2) LDA (közös kovariancia)
S = zeros(7);  for c = 1:C, D = Ztr(ytr == c, :) - mk(c, :);  S = S + D.'*D; end
S = S/(1000 - C);  [~, c2] = max(Zte*(S\mk.') - 0.5*sum((mk/S).*mk, 2).', [], 2);
L = zeros(500, C);                                  % 3) Gauss-féle naiv Bayes
for c = 1:C, v = var(Ztr(ytr == c, :));  L(:, c) = sum(-0.5*log(v) - (Zte - mk(c, :)).^2./(2*v), 2); end
[~, c3] = max(L, [], 2);
I = knn_szomszedok(Ztr, Zte, 5);  c4 = knn_osztaly(I, ytr, 5, C);   % 4) kNN, k = 5
T = fa_osztaly_epit(Ztr, ytr, C, 5, 5);  c5 = fa_becsul(T, Zte);    % 5) osztályozó fa (Gini), mélység 5
modszer = {'logisztikus (OvR)', 'LDA', 'naiv Bayes', 'kNN (k = 5)', 'fa (mélység 5)'};  cc = [c1 c2 c3 c4 c5];
for i = 1:5, fprintf('%-18s pontosság: %.3f\n', modszer{i}, mean(cc(:, i) == yte)); end
K = accumarray([yte c2], 1, [C C]);
fprintf('az LDA keveredési mátrixa (sor: valódi, oszlop: becsült):\n');
for c = 1:C, fprintf('  %-12s %s\n', nev{c}, sprintf('%4d', K(c, :))); end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
K5 = accumarray([yte c5], 1, [C C]);
subplot(1, 2, 1); imagesc(K); colormap(flipud(gray)); axis square; title('LDA')
set(gca, 'XTick', 1:C, 'XTickLabel', nev, 'YTick', 1:C, 'YTickLabel', nev, 'FontSize', 7, 'XTickLabelRotation', 45)
for i = 1:C, for j = 1:C, text(j, i, num2str(K(i, j)), 'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 8); end, end
xlabel('becsült'); ylabel('valódi')
subplot(1, 2, 2); imagesc(K5); axis square; title('osztályozó fa')
set(gca, 'XTick', 1:C, 'XTickLabel', nev, 'YTick', 1:C, 'YTickLabel', nev, 'FontSize', 7, 'XTickLabelRotation', 45)
for i = 1:C, for j = 1:C, text(j, i, num2str(K5(i, j)), 'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 8); end, end
xlabel('becsült')
abra_mentes(f2, 'k2_ch06_keveredes', [15 7.5]);

%% 6.3. példa – jellemzők a fizikai tudásból: PCA-maradékok mint bemenetek
% <<pelda3>>
Zn = Ztr(ytr == 1, :);  [~, ~, V] = svd(Zn - mean(Zn), 'econ');  Pp = V(:, 1:4);   % normál üzem PCA-ja, K = 4
Etr = Ztr - Ztr*(Pp*Pp.');  Ete = Zte - Zte*(Pp*Pp.');                            % maradékok (7 dimenzió)
Ftr = [Ztr*Pp, Etr];  Fte = [Zte*Pp, Ete];                                          % score-ok + maradékok
I2 = knn_szomszedok(Etr, Ete, 5);  d4 = knn_osztaly(I2, ytr, 5, C);
T2 = fa_osztaly_epit(Ftr, ytr, C, 5, 5);  d5 = fa_becsul(T2, Fte);
fprintf('kNN (k = 5) a maradékokon: %.3f; fa (mélység 5) score-okon és maradékokon: %.3f\n', mean(d4 == yte), mean(d5 == yte));
% <<pelda3_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
yv = [1 1 1 1 1 1 1 1 0 0 0 0 0];  yp = [0 0 0 1 1 1 1 1 0 0 0 1 1];
TP = sum(yp & yv);  FP = sum(yp & ~yv);  FN = sum(~yp & yv);  TN = sum(~yp & ~yv);
fprintf('6.1: TP %d FP %d FN %d TN %d; pontosság %.3f, precizitás %.3f, felidézés %.3f, F1 %.3f, specificitás %.3f\n', ...
    TP, FP, FN, TN, (TP + TN)/13, TP/(TP + FP), TP/(TP + FN), 2*TP/(2*TP + FP + FN), TN/(TN + FP));
H = @(a, b) -(a/(a + b))*log2(a/(a + b)) - (b/(a + b))*log2(b/(a + b));
fprintf('6.2: H(S) = %.4f; A1: H = %.4f, %.4f, nyereség %.4f; A2: H = %.4f, %.4f, nyereség %.4f\n', H(29, 35), ...
    H(21, 5), H(8, 30), H(29, 35) - 26/64*H(21, 5) - 38/64*H(8, 30), H(18, 33), H(11, 2), ...
    H(29, 35) - 51/64*H(18, 33) - 13/64*H(11, 2));
gini = @(a, b) 1 - (a/(a + b))^2 - (b/(a + b))^2;
fprintf('     Gini: S %.4f; A1 csökkenés %.4f; A2 csökkenés %.4f\n', gini(29, 35), ...
    gini(29, 35) - 26/64*gini(21, 5) - 38/64*gini(8, 30), gini(29, 35) - 51/64*gini(18, 33) - 13/64*gini(11, 2));
fprintf('6.3: P(hibás | Gép2) = %.4f; naiv Bayes: P(gyalog | X) = %.4f\n', 0.5*0.01/0.4, (3/10)*(10/30)/(4/30));
e = 1/8;  a = 0.5*log((1 - e)/e);  w = [7*e*exp(-a), e*exp(a)];
fprintf('6.4: amount of say = %.4f; új súlyok: helyes %.4f, hibás %.4f; normálva: %.4f, %.4f\n', a, e*exp(-a), e*exp(a), ...
    e*exp(-a)/sum(w), e*exp(a)/sum(w));
[ps, o] = sort(p, 'descend');  ys = yb(o);  tp = cumsum(ys);  j = find(tp/sum(yb) >= 0.99, 1);
fprintf('6.5: küszöb a 99 %%-os felidézéshez: p >= %.3f; ekkor precizitás %.3f, FP = %d\n', ps(j), tp(j)/j, j - tp(j));
