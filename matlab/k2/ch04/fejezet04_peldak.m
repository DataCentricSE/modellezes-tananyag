%% II. kötet, 4. fejezet – Regressziós technikák
% Futtatás a matlab/k2/ch04 mappából:  >> fejezet04_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'));
adat = fullfile('..', '..', '..', 'adatok');

%% 4.1. példa – többváltozós lineáris regresszió: a kombinált ciklusú erőmű (CCPP)
% <<pelda1>>
C = readmatrix(fullfile(adat, 'ccpp.csv'), 'NumHeaderLines', 1, 'Delimiter', ',');   % AT, V, AP, RH, PE
X = C(:, 1:4);  y = C(:, 5);  n = numel(y);
te = mod((1:n).', 4) == 0;  tr = ~te;              % minden 4. minta teszt (25 %)
A = [ones(n, 1) X];
b = A(tr, :)\y(tr);                                % legkisebb négyzetek (QR-felbontással)
fprintf('tanító: %d, teszt: %d minta\n', sum(tr), sum(te));
fprintf('PE = %.2f %+.4f AT %+.4f V %+.4f AP %+.4f RH  [MW]\n', b);
fprintf('standardizált együtthatók (MW/szórás): %s\n', sprintf('%+.2f ', b(2:5).*std(X(tr, :)).'));
fprintf('%-8s %7s %7s %7s %7s\n', 'halmaz', 'R2', 'R2korr', 'MAE', 'RMSE');
mtr = regr_metrika(y(tr), A(tr, :)*b, 5);  mte = regr_metrika(y(te), A(te, :)*b, 5);
fprintf('%-8s %7.4f %7.4f %7.3f %7.3f\n', 'tanító', mtr.R2, mtr.R2korr, mtr.MAE, mtr.RMSE);
fprintf('%-8s %7.4f %7.4f %7.3f %7.3f\n', 'teszt', mte.R2, mte.R2korr, mte.MAE, mte.RMSE);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); plot(y(te), A(te, :)*b, '.', 'MarkerSize', 4); hold on; plot([420 500], [420 500], 'k-')
grid on; axis square; xlabel('mért PE [MW]'); ylabel('becsült PE [MW]'); title('teszthalmaz')
subplot(1, 2, 2); plot(X(te, 1), y(te) - A(te, :)*b, '.', 'MarkerSize', 4); grid on
xlabel('AT [°C]'); ylabel('maradék [MW]'); title('maradék a hőmérséklet függvényében')
abra_mentes(f1, 'k2_ch04_ccpp_lin', [16 7]);

%% 4.2. példa – polinomiális bázisfüggvények és túltanulás
% <<pelda2>>
mu = mean(X(tr, :));  sd = std(X(tr, :));  Z = (X - mu)./sd;   % skálázás a tanító adatokkal
itr = find(tr);  kis = itr(1:40);                                % kis tanítóhalmaz: 40 minta
fprintf('%-4s %4s %12s %12s %12s %12s\n', 'fok', 'K', 'tan. (6426)', 'teszt', 'tan. (40)', 'teszt');
E2 = zeros(3, 4);
for d = 1:3
    P = polijellemzo(Z, d);
    w = P(tr, :)\y(tr);  wk = P(kis, :)\y(kis);
    E2(d, :) = [rmse_(y(tr), P(tr, :)*w), rmse_(y(te), P(te, :)*w), ...
                rmse_(y(kis), P(kis, :)*wk), rmse_(y(te), P(te, :)*wk)];
    fprintf('%-4d %4d %12.3f %12.3f %12.3f %12.3f\n', d, size(P, 2), E2(d, :));
end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
plot(1:3, E2(:, 1), 'bo-', 1:3, E2(:, 2), 'bs--', 1:3, E2(:, 3), 'ro-', 1:3, E2(:, 4), 'rs--', 'LineWidth', 1.2)
set(gca, 'XTick', 1:3, 'YScale', 'log'); grid on; xlabel('a polinom fokszáma'); ylabel('RMSE [MW]')
legend('tanító (6426 minta)', 'teszt (6426 mintás modell)', 'tanító (40 minta)', 'teszt (40 mintás modell)', ...
    'Location', 'northwest')
abra_mentes(f2, 'k2_ch04_polinom', [12 7.5]);

%% 4.3. példa – gradiens módszer (gradient descent)
% <<pelda3>>
Atr = [ones(sum(tr), 1) Z(tr, :)];  yt = y(tr);  N = numel(yt);
wLS = Atr\yt;  JLS = mean((Atr*wLS - yt).^2)/2;
lam = eig(Atr.'*Atr/N);
fprintf('a Hesse-mátrix sajátértékei: %s; alfa_max = 2/lambda_max = %.4f\n', sprintf('%.4f ', lam), 2/max(lam));
alfak = [0.01 0.1 0.5 0.9];  Jt = cell(size(alfak));
for a = 1:numel(alfak)
    w = zeros(5, 1);  J = zeros(2000, 1);
    for k = 1:2000
        g = Atr.'*(Atr*w - yt)/N;                  % J(w) = 1/(2N) ||A w - y||^2 gradiense
        w = w - alfak(a)*g;  J(k) = mean((Atr*w - yt).^2)/2;
        if norm(g) < 1e-6 || J(k) > 1e10, break; end
    end
    Jt{a} = J(1:k);
    if J(k) > 1e10, fprintf('alfa = %.2f: %4d lépés után divergál (J = %.1e)\n', alfak(a), k, J(k));
    else, fprintf('alfa = %.2f: %4d lépés, J = %.4f (J_LS = %.4f), max|w - w_LS| = %.1e\n', ...
                  alfak(a), k, J(k), JLS, max(abs(w - wLS))); end
end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
st = {'b-', 'r-', 'g-', 'k--'};
for a = 1:numel(alfak), semilogy(1:numel(Jt{a}), Jt{a} - JLS + 1e-12, st{a}, 'LineWidth', 1.2); hold on; end
grid on; xlabel('iteráció'); ylabel('J(w) - J_{LS}'); ylim([1e-10 1e6]); xlim([0 2000])
legend('\alpha = 0,01', '\alpha = 0,1', '\alpha = 0,5', '\alpha = 0,9 (divergál)', 'Location', 'northeast')
abra_mentes(f3, 'k2_ch04_gradiens', [12 7]);

%% 4.4. példa – ridge és LASSO: a desztillációs torony kollineáris bemenetei
% <<pelda4>>
fd = fullfile(adat, 'distillation-tower.csv');
Dm = readmatrix(fd, 'NumHeaderLines', 1, 'Delimiter', ',');   % az 1. (dátum) oszlop itt NaN, nem használjuk
fid = fopen(fd);  nevek = strsplit(fgetl(fid), ',');  fclose(fid);  nevek = nevek(2:end-1);
Xd = Dm(:, 2:end-1);  yd = Dm(:, end);  nd = numel(yd);
trd = (1:nd).' <= 177;  ted = ~trd;                % időrendi felosztás: első 70 % tanító
mud = mean(Xd(trd, :));  sdd = std(Xd(trd, :));  Zd = (Xd - mud)./sdd;
bo = [ones(sum(trd), 1) Zd(trd, :)]\yd(trd);
fprintf('OLS (26 bemenet): teszt RMSE = %.3f, max |b_j| = %.0f\n', ...
    rmse_(yd(ted), [ones(sum(ted), 1) Zd(ted, :)]*bo), max(abs(bo(2:end))));
lr = logspace(-2, 3, 26);                          % ridge: lambda-rács
[cvr, Wr] = cv_regularizalt(Xd(trd, :), yd(trd), lr, 'ridge', 5);
[~, ir] = min(cvr);  [w, w0] = ridge_illeszt(Zd(trd, :), yd(trd), lr(ir));
fprintf('ridge: lambda = %.3g (CV-RMSE = %.3f), teszt RMSE = %.3f, max |w_j| = %.2f\n', lr(ir), cvr(ir), ...
    rmse_(yd(ted), w0 + Zd(ted, :)*w), max(abs(w)));
ll = logspace(0.5, -2, 11);                        % LASSO: csökkenő lambda (melegindítás)
[cvl, Wl] = cv_regularizalt(Xd(trd, :), yd(trd), ll, 'lasso', 5);
[~, il] = min(cvl);  w0 = mean(yd(trd));  wl = lasso_cd(Zd(trd, :), yd(trd) - w0, ll(il));
fprintf('LASSO: lambda = %.3g (CV-RMSE = %.3f), teszt RMSE = %.3f, %d nemnulla együttható:\n', ll(il), ...
    cvl(il), rmse_(yd(ted), w0 + Zd(ted, :)*wl), nnz(wl));
fprintf('  %s\n', strjoin(nevek(wl ~= 0), ', '));
% relaxed LASSO: a LASSO csak kiválaszt, az együtthatókat OLS adja; lambda az „egy standard hiba” szabállyal
[cvx, ~, sex] = cv_regularizalt(Xd(trd, :), yd(trd), ll, 'relax', 5);
[~, im] = min(cvx);  i1 = find(cvx.^2 <= cvx(im)^2 + sex(im), 1);       % a legnagyobb ilyen lambda (ll csökkenő)
S = Wl(:, i1) ~= 0;  bx = [ones(sum(trd), 1) Zd(trd, S)]\yd(trd);
fprintf('relaxed LASSO: CV-minimum lambda = %.3g (CV-RMSE = %.3f, SE(MSE) = %.2f); 1-SE szabály: lambda = %.3g (CV-RMSE = %.3f)\n', ...
    ll(im), cvx(im), sex(im), ll(i1), cvx(i1));
fprintf('  %d változó: %s; teszt RMSE = %.3f\n', sum(S), strjoin(nevek(S), ', '), ...
    rmse_(yd(ted), [ones(sum(ted), 1) Zd(ted, S)]*bx));
% <<pelda4_vege>>
f4 = figure('Visible', 'off');
subplot(1, 2, 1); semilogx(lr, Wr.', 'LineWidth', 0.8); hold on; plot(lr(ir)*[1 1], [-6 6], 'k--'); grid on
xlabel('\lambda'); ylabel('együttható (standardizált)'); title('ridge'); ylim([-6 6])
subplot(1, 2, 2); semilogx(ll, Wl.', 'LineWidth', 0.8); hold on; plot(ll(il)*[1 1], [-6 6], 'k--'); grid on
xlabel('\lambda'); title('LASSO'); ylim([-6 6])
abra_mentes(f4, 'k2_ch04_regularizacio', [16 7]);

%% 4.5. példa – nemparaméteres modellek: k legközelebbi szomszéd, regressziós fa, bagging
% <<pelda5>>
I = knn_szomszedok(Z(tr, :), Z(te, :), 50);
fprintf('kNN  k = 1, 3, 5, 10, 20, 50: teszt RMSE =');
for k = [1 3 5 10 20 50], fprintf(' %.3f', rmse_(y(te), mean(yt(I(:, 1:k)), 2))); end
fprintf('\n%-10s %7s %7s %10s %10s\n', 'fa mélység', 'csomó', 'levél', 'tan. RMSE', 'teszt RMSE');
melyseg = [2 4 6 8 10 15];  E5 = zeros(numel(melyseg), 2);
for i = 1:numel(melyseg)
    T = fa_epit(X(tr, :), yt, melyseg(i), 5);
    E5(i, :) = [rmse_(yt, fa_becsul(T, X(tr, :))), rmse_(y(te), fa_becsul(T, X(te, :)))];
    fprintf('%-10d %7d %7d %10.3f %10.3f\n', melyseg(i), size(T, 1), sum(T(:, 1) == 0), E5(i, :));
end
s = 1;  Pb = zeros(sum(te), 1);  Eb = zeros(30, 1);   % bagging: 30 fa bootstrap mintákon
for m = 1:30
    [ib, s] = pm_minta(N, s);
    T = fa_epit(X(itr(ib), :), yt(ib), 15, 5);
    Pb = Pb + fa_becsul(T, X(te, :));  Eb(m) = rmse_(y(te), Pb/m);
end
fprintf('bagging (30 fa, mélység 15): teszt RMSE = %.3f\n', Eb(30));
% gradiens boosting: sekély fák egymás után, mindegyik az addigi együttes maradékára; nu: tanulási ráta
nu = 0.3;  M = 200;  va = mod((1:N).', 5) == 0;  ta = ~va;  Xt = X(tr, :);   % a tanítóminták ötöde validáció
Fv = mean(yt(ta))*ones(N, 1);  Ev = zeros(M, 1);
for m = 1:M
    T = fa_epit(Xt(ta, :), yt(ta) - Fv(ta), 6, 5);  Fv = Fv + nu*fa_becsul(T, Xt);  Ev(m) = rmse_(yt(va), Fv(va));
end
fprintf('boosting (mélység 6, nu = 0,3), validációs RMSE 10, 50, 100, 200 fával: %s\n', sprintf('%.3f ', Ev([10 50 100 200])));
F = mean(yt)*ones(N, 1);  Ft = mean(yt)*ones(sum(te), 1);  Egb = zeros(M, 1);  % végső modell a teljes tanítóhalmazon
for m = 1:M
    T = fa_epit(Xt, yt - F, 6, 5);  F = F + nu*fa_becsul(T, Xt);  Ft = Ft + nu*fa_becsul(T, X(te, :));
    Egb(m) = rmse_(y(te), Ft);
end
fprintf('boosting (200 fa): tanító RMSE = %.3f, teszt RMSE = %.3f (R2 = %.4f)\n', rmse_(yt, F), Egb(M), ...
    1 - sum((y(te) - Ft).^2)/sum((y(te) - mean(y(te))).^2));
% <<pelda5_vege>>
f5 = figure('Visible', 'off');
plot(melyseg, E5(:, 1), 'bo-', melyseg, E5(:, 2), 'rs-', 'LineWidth', 1.2); hold on
plot([0 16], Eb(30)*[1 1], 'g--', [0 16], Egb(M)*[1 1], 'm-.', [0 16], mte.RMSE*[1 1], 'k:', 'LineWidth', 1.2); grid on
xlabel('a fa mélysége'); ylabel('RMSE [MW]')
legend('tanító', 'teszt', 'bagging (30 fa), teszt', 'boosting (200 fa), teszt', 'lineáris regresszió, teszt', 'Location', 'northeast')
abra_mentes(f5, 'k2_ch04_fa', [12 7]);
f5b = figure('Visible', 'off');
subplot(1, 2, 1); plot(1:30, Eb, 'g-', 1:M, Egb, 'm-', 1:M, Ev, 'm:', 'LineWidth', 1.2); grid on; ylim([3 5])
xlabel('fák száma'); ylabel('RMSE [MW]'); legend('bagging, teszt', 'boosting, teszt', 'boosting, validációs', 'Location', 'northeast')
subplot(1, 2, 2); plot(y(te), Ft, '.', 'MarkerSize', 4); hold on; plot([420 500], [420 500], 'k-'); grid on; axis square
xlabel('mért PE [MW]'); ylabel('becsült PE [MW]'); title('boosting, teszthalmaz')
abra_mentes(f5b, 'k2_ch04_boosting', [16 7]);

%% 4.6. példa – dinamikus soft sensor: késleltetett bemenetek a debutanizerben
% <<pelda6>>
B = readmatrix(fullfile(adat, 'debutanizer.csv'));  U = B(:, 1:7);  yb = B(:, 8);  nb = numel(yb);
kesl = {0, [0 5 10 15 20]};  Yh = cell(1, 2);
for v = 1:2
    L = max(kesl{v});  F = [];
    for l = kesl{v}, F = [F, U(L + 1 - l:nb - l, :)]; end %#ok<AGROW>
    yy = yb(L + 1:end);  m = numel(yy);  h = floor(m/2);  Ab = [ones(m, 1) F];
    bb = Ab(1:h, :)\yy(1:h);  Yh{v} = [(L + 1:nb).', yy, Ab*bb];
    mt = regr_metrika(yy(1:h), Ab(1:h, :)*bb);  mv = regr_metrika(yy(h + 1:end), Ab(h + 1:end, :)*bb);
    fprintf('késleltetések %-16s %2d bemenet: tanító RMSE %.4f, teszt RMSE %.4f, teszt R2 %+.3f\n', ...
        mat2str(kesl{v}), size(F, 2), mt.RMSE, mv.RMSE, mv.R2);
end
% <<pelda6_vege>>
f6 = figure('Visible', 'off');
ab = 1800:2100;  i1 = ismember(Yh{1}(:, 1), ab);  i2 = ismember(Yh{2}(:, 1), ab);
plot(ab, yb(ab), 'k', Yh{1}(i1, 1), Yh{1}(i1, 3), 'b-', Yh{2}(i2, 1), Yh{2}(i2, 3), 'r-', 'LineWidth', 1.1)
grid on; xlabel('mintaszám'); ylabel('y (butántartalom, skálázott)')
legend('mért', 'statikus modell', 'késleltetett bemenetekkel', 'Location', 'northwest')
abra_mentes(f6, 'k2_ch04_debutanizer', [14 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
for a = [0.8 1.0 1.1]
    x = -4;  xs = zeros(1, 30);
    for k = 1:30, x = x - a*2*x;  xs(k) = x; end
    fprintf('4.1: alfa = %.1f: x1..x5 = %s, x30 = %.4g\n', a, sprintf('%.4g ', xs(1:5)), xs(30));
end
b1 = A(tr, 1:2)\y(tr);
m1 = regr_metrika(y(tr), A(tr, 1:2)*b1, 2);  m1t = regr_metrika(y(te), A(te, 1:2)*b1);
fprintf('4.2: csak AT: PE = %.2f %+.4f AT; R2 = %.4f, R2korr = %.4f, teszt RMSE = %.3f\n', b1, m1.R2, m1.R2korr, m1t.RMSE);
fk = mod((1:N).' - 1, 5) + 1;  kk = [1 3 5 10 20 50];  sk = zeros(size(kk));
for h = 1:5
    Ih = knn_szomszedok(Z(itr(fk ~= h), :), Z(itr(fk == h), :), 50);  yh = yt(fk ~= h);
    for j = 1:numel(kk), sk(j) = sk(j) + sum((yt(fk == h) - mean(yh(Ih(:, 1:kk(j))), 2)).^2); end
end
[~, j] = min(sk);
fprintf('4.3: kNN 5-szörös CV-RMSE (k = %s): %s -> k = %d, teszt RMSE = %.3f\n', mat2str(kk), ...
    sprintf('%.3f ', sqrt(sk/N)), kk(j), rmse_(y(te), mean(yt(I(:, 1:kk(j))), 2)));
w03 = lasso_cd(Zd(trd, :), yd(trd) - mean(yd(trd)), 0.3);  sel = find(w03 ~= 0);
br = [ones(sum(trd), 1) Zd(trd, sel)]\yd(trd);
fprintf('4.4: LASSO lambda = 0.3: %s; teszt RMSE %.3f; OLS ugyanezekkel: %.3f\n', strjoin(nevek(sel), ', '), ...
    rmse_(yd(ted), mean(yd(trd)) + Zd(ted, :)*w03), rmse_(yd(ted), [ones(sum(ted), 1) Zd(ted, sel)]*br));
fprintf('4.5: bagging teszt RMSE 1, 5, 10, 20, 30 fával: %s\n', sprintf('%.3f ', Eb([1 5 10 20 30])));
