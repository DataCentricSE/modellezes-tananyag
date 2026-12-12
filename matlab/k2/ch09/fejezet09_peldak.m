%% II. kötet, 9. fejezet – Idősorok elemzése és előrejelzése
% Futtatás a matlab/k2/ch09 mappából:  >> fejezet09_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch05'), fullfile('..', 'ch04'));   % pm_normal, rmse_
adat = fullfile('..', '..', '..', 'adatok');

%% Adat: egy üzem napi gőzfogyasztása (szimulált: trend + heti szezonalitás + autokorrelált zaj)
n = 210;  t = (1:n).';  Sv = [8 6 4 3 1 -10 -12].';          % hétfő ... vasárnap [t/nap]
[z, ~] = pm_normal(n, 2024);  e = zeros(n, 1);  e(1) = 2*z(1);
for k = 2:n, e(k) = 0.5*e(k - 1) + 2*z(k); end
gozfogy = 120 + 0.05*t + Sv(mod(t - 1, 7) + 1) + e;
ntr = 182;  ytr = gozfogy(1:ntr);  yte = gozfogy(ntr + 1:end);    % 26 hét tanító, 4 hét teszt

%% 9.1. példa – klasszikus additív felbontás
% <<pelda1>>
m = 7;  T = NaN(ntr, 1);
for k = 4:ntr - 3, T(k) = mean(ytr(k - 3:k + 3)); end         % 7-MA trend (m páratlan)
d = ytr - T;  Sidx = zeros(m, 1);
for j = 1:m, dj = d(j:m:end);  Sidx(j) = mean(dj(~isnan(dj))); end         % szezonális indexek
Sidx = Sidx - mean(Sidx);  S = Sidx(mod((1:ntr).' - 1, m) + 1);  R = ytr - T - S;
fprintf('szezonális indexek (H K Sz Cs P Szo V): %s\n', sprintf('%+.2f ', Sidx));
fprintf('trend: %.2f (4. nap) -> %.2f (179. nap); maradék szórása %.3f\n', T(4), T(ntr - 3), std(R(~isnan(R))));
r = acf_pacf(R(4:ntr - 3), 3);  fprintf('a maradék autokorrelációja (1-3): %s\n', sprintf('%.3f ', r));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(4, 1, 1); plot(t(1:ntr), ytr, 'k'); ylabel('y [t/nap]'); grid on; title('gőzfogyasztás')
subplot(4, 1, 2); plot(t(1:ntr), T, 'b'); ylabel('trend'); grid on
subplot(4, 1, 3); plot(t(1:ntr), S, 'g'); ylabel('szezon'); grid on
subplot(4, 1, 4); plot(t(1:ntr), R, 'r.-'); ylabel('maradék'); xlabel('nap'); grid on
abra_mentes(f1, 'k2_ch09_felbontas', [15 12]);

%% 9.2. példa – exponenciális simítás és Holt-Winters-előrejelzés
% <<pelda2>>
rac = 0.05:0.05:0.95;  best = [Inf 0 0 0];
for a = rac, for b = [0 0.01 0.02 0.05 0.1], for g = [0 0.05 0.1 0.2 0.3]
    [~, sse] = holt_winters(ytr, m, a, b, g, 0);
    if sse < best(1), best = [sse a b g]; end
end, end, end
[yh, ~, L, Bt] = holt_winters(ytr, m, best(2), best(3), best(4), 28);
fprintf('Holt-Winters (additív): alfa = %.2f, beta = %.2f, gamma = %.2f; egylépéses RMSE (tanító) = %.3f\n', ...
    best(2:4), sqrt(best(1)/(ntr - m)));
fprintf('utolsó szint %.2f, trend %.4f t/nap/nap\n', L(end), Bt(end));
ses = zeros(1, numel(rac));
for i = 1:numel(rac)                               % egyszerű exponenciális simítás (szezon nélkül)
    l = ytr(1);  s2 = 0;
    for k = 2:ntr, s2 = s2 + (ytr(k) - l)^2;  l = rac(i)*ytr(k) + (1 - rac(i))*l; end
    ses(i) = s2;
end
[~, ia] = min(ses);  l = ytr(1);  for k = 2:ntr, l = rac(ia)*ytr(k) + (1 - rac(ia))*l; end
fprintf('4 hetes előrejelzés RMSE: naiv %.2f, szezonális naiv %.2f, átlag %.2f, SES (alfa = %.2f) %.2f, Holt-Winters %.2f\n', ...
    rmse_(yte, ytr(end)*ones(28, 1)), rmse_(yte, repmat(ytr(end - 6:end), 4, 1)), rmse_(yte, mean(ytr)*ones(28, 1)), ...
    rac(ia), rmse_(yte, l*ones(28, 1)), rmse_(yte, yh(ntr + 1:end)));
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
plot(t, gozfogy, 'k.-', 'MarkerSize', 6); hold on; plot(t(m + 1:ntr), yh(m + 1:ntr), 'b-'); plot(t(ntr + 1:end), yh(ntr + 1:end), 'r-', 'LineWidth', 1.5)
plot([ntr ntr] + 0.5, [95 145], 'k:'); grid on; xlabel('nap'); ylabel('gőzfogyasztás [t/nap]'); xlim([120 210])
legend('mért', 'egylépéses becslés', 'előrejelzés (28 nap)', 'Location', 'southwest')
abra_mentes(f2, 'k2_ch09_holtwinters', [14 6.5]);

%% 9.3. példa – AR-modellek a debutanizer butántartalmára
% <<pelda3>>
B = readmatrix(fullfile(adat, 'debutanizer.csv'));  yb = B(:, 8);  nb = numel(yb);  h = floor(nb/2);
[r, ph] = acf_pacf(yb(1:h), 10);
fprintf('ACF (1-5):  %s\nPACF (1-5): %s\n', sprintf('%.3f ', r(1:5)), sprintf('%+.3f ', ph(1:5)));
fprintf('%-3s %9s %9s %9s\n', 'p', 'szigma', 'AIC', 'BIC');
aic = zeros(10, 1);
for p = 1:10
    [~, ~, s2, A] = ar_illeszt(yb(11 - p:h), p);  N = size(A, 1);      % azonos mintán (t = 11..h)
    aic(p) = N*log(s2) + 2*(p + 1);  bic = N*log(s2) + log(N)*(p + 1);
    if any(p == [1 2 3 4 5 8 10]), fprintf('%-3d %9.5f %9.1f %9.1f\n', p, sqrt(s2), aic(p), bic); end
end
[~, pa] = min(aic);  [c, phi] = ar_illeszt(yb(1:h), pa);
yh1 = NaN(nb, 1);  for k = h + 1:nb, yh1(k) = c + phi.'*yb(k - 1:-1:k - pa); end
fprintf('AIC szerint p = %d; egylépéses teszt RMSE: AR %.4f, naiv (y(t-1)) %.4f\n', pa, ...
    rmse_(yb(h + 1:end), yh1(h + 1:end)), rmse_(yb(h + 1:end), yb(h:end - 1)));
H = [1 5 10 20];  eh = zeros(size(H));             % többlépéses előrejelzés (rekurzív)
for i = 1:numel(H)
    hh = H(i);  err = [];
    for k = h + 1:nb - hh + 1
        v = yb(k - pa:k - 1);
        for j = 1:hh, v = [v; c + phi.'*v(end:-1:end - pa + 1)]; end %#ok<AGROW>
        err(end + 1) = v(end) - yb(k + hh - 1); %#ok<AGROW>
    end
    eh(i) = sqrt(mean(err.^2));
end
fprintf('h lépéses előrejelzés RMSE (h = 1, 5, 10, 20): %s; a teszt szórása %.4f\n', sprintf('%.4f ', eh), std(yb(h + 1:end)));
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
subplot(1, 2, 1); bar(1:10, r); hold on; plot([0 11], 1.96/sqrt(h)*[1 1], 'r--', [0 11], -1.96/sqrt(h)*[1 1], 'r--'); grid on
xlabel('késleltetés'); title('ACF'); ylim([-1 1])
subplot(1, 2, 2); bar(1:10, ph); hold on; plot([0 11], 1.96/sqrt(h)*[1 1], 'r--', [0 11], -1.96/sqrt(h)*[1 1], 'r--'); grid on
xlabel('késleltetés'); title('PACF'); ylim([-1 1])
abra_mentes(f3, 'k2_ch09_acf', [14 5.5]);

%% 9.4. példa – ARX-modell: a bemenetek és a késleltetett mérés együtt
% <<pelda4>>
Ub = B(:, 1:7);  kesl = [0 5 10 15 20];  Hx = [1 5 10 14 20];  hs = 20 + floor((nb - 20)/2);   % felosztás, mint a 4.6. példában
E4 = zeros(numel(Hx), 4);  R4 = zeros(numel(Hx), 1);
fprintf('%-3s %8s %8s %8s %8s %8s\n', 'h', 'naiv', 'AR', 'FIR', 'ARX', 'R2(ARX)');
for i = 1:numel(Hx)
    hh = Hx(i);  t = (22:nb).';  ta = t <= hs;  te = ~ta;               % közvetlen hh lépéses becslő
    Fu = [];  for l = kesl, Fu = [Fu, Ub(t - l, :)]; end %#ok<AGROW>     % a bemenetek késleltetett értékei
    Fy = [yb(t - hh), yb(t - hh - 1)];                                    % az utolsó két ismert mérés
    modell = {Fy, Fu, [Fu Fy]};  E4(i, 1) = rmse_(yb(t(te)), yb(t(te) - hh));
    for j = 1:3
        A = [ones(numel(t), 1) modell{j}];  b = A(ta, :)\yb(t(ta));  yh = A(te, :)*b;
        E4(i, j + 1) = rmse_(yb(t(te)), yh);
    end
    R4(i) = 1 - sum((yb(t(te)) - yh).^2)/sum((yb(t(te)) - mean(yb(t(te)))).^2);
    fprintf('%-3d %8.4f %8.4f %8.4f %8.4f %8.3f\n', hh, E4(i, :), R4(i));
    if hh == 14, t14 = t(te);  y14 = yh;  A = [ones(numel(t), 1) Fu];  f14 = A(te, :)*(A(ta, :)\yb(t(ta))); end
end
% <<pelda4_vege>>
f4 = figure('Visible', 'off');
subplot(1, 2, 1); plot(Hx, E4(:, 1), 'k:o', Hx, E4(:, 2), 'b-s', Hx, E4(:, 3), 'g-^', Hx, E4(:, 4), 'r-d', 'LineWidth', 1.2); grid on
xlabel('h (a mérés késése, minta)'); ylabel('teszt RMSE'); legend('naiv', 'AR', 'FIR', 'ARX', 'Location', 'northwest')
subplot(1, 2, 2); ii = 1:400;  plot(t14(ii), yb(t14(ii)), 'k-', t14(ii), f14(ii), 'g-', t14(ii), y14(ii), 'r-', 'LineWidth', 1.1); grid on
xlabel('minta'); ylabel('butántartalom (normált)'); legend('mért', 'FIR', 'ARX (h = 14)', 'Location', 'best'); xlim([t14(1) t14(400)])
abra_mentes(f4, 'k2_ch09_arx', [16 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
el = [2354.34 2379.71 2318.52 2468.99 2386.09 2569.47 2575.72];
fprintf('9.1: 5-MA (1991, 1992, 1993): %s\n', sprintf('%.2f ', [mean(el(1:5)) mean(el(2:6)) mean(el(3:7))]));
ys = [10 12 11 13 15];  l = 10;  f = zeros(1, 5);
for k = 1:5, f(k) = l;  l = 0.5*ys(k) + 0.5*l; end
fprintf('9.2: SES (alfa = 0.5, l0 = 10): egylépéses becslések %s; következő %.4f\n', sprintf('%.3f ', f), l);
yd = [3 5 9 15 23 33];
fprintf('9.3: (1-B)y = %s; (1-B)^2 y = %s\n', sprintf('%g ', diff(yd)), sprintf('%g ', diff(yd, 2)));
fprintf('9.4: AR(1) y = 18 - 0.8 y(t-1): átlag %.3f; AR(2) y = 8 - 1.3 y(t-1) - 0.7 y(t-2): átlag %.3f, |gyökök| %s\n', ...
    18/1.8, 8/3, sprintf('%.4f ', abs(roots([1 1.3 0.7]))));
Rg = [ones(n - 7, 1), gozfogy(1:n - 7)];  bs = Rg(1:ntr - 7, :)\gozfogy(8:ntr);
fprintf('9.5: y(t) = a + b y(t-7) a gőzfogyasztásra: a = %.2f, b = %.3f; egylépéses (7 napos) teszt RMSE %.2f\n', bs, ...
    rmse_(gozfogy(ntr + 1:end), Rg(ntr - 6:end, :)*bs));
