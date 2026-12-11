%% II. kötet, 8. fejezet – Neurális hálózatok
% Futtatás a matlab/k2/ch08 mappából:  >> fejezet08_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch05'), fullfile('..', 'ch04'));   % pm_normal, rmse_
adat = fullfile('..', '..', '..', 'adatok');

%% 8.1. példa – előreterjesztés kézzel
% <<pelda1>>
f = @(x) exp(x)./(1 + exp(x));                    % logisztikus aktiváció
x = [1 -1 2];  W1 = [0.5 -0.1 -0.2; 0.6 0.1 0.7];  w2 = [0.1 -0.2];
I1 = x*W1.';  O1 = f(I1);  I2 = O1*w2.';  O2 = f(I2);
fprintf('rejtett réteg: I1 = [%.3f %.3f], O1 = [%.3f %.3f]\n', I1, O1);
fprintf('kimenet: I2 = %.4f, y = %.4f; hiba (2 - y)^2 = %.4f\n', I2, O2, (2 - O2)^2);
% <<pelda1_vege>>

%% 8.2. példa – a CCPP teljesítménye neurális hálóval
% <<pelda2>>
C = readmatrix(fullfile(adat, 'ccpp.csv'), 'NumHeaderLines', 1, 'Delimiter', ',');
X = C(:, 1:4);  y = C(:, 5);  n = numel(y);  te = mod((1:n).', 4) == 0;  tr = ~te;
itr = find(tr);  va = itr(mod(1:numel(itr), 5) == 0);  ta = itr(mod(1:numel(itr), 5) ~= 0);   % validáció: a tanítóadatok 1/5-e
mx = mean(X(ta, :));  sx = std(X(ta, :));  my = mean(y(ta));  sy = std(y(ta));
Z = (X - mx)./sx;  yz = (y - my)/sy;                % a kimenetet is standardizáljuk
s = 42;  [P0, s] = mlp_init(4, 10, s);
[P, Jt, Jv, best] = mlp_tanit(P0, Z(ta, :), yz(ta), Z(va, :), yz(va), 5000, 0.03);
yh = my + sy*mlp_elore(P, Z);
fprintf('4-10-1 háló, %d paraméter; legjobb validációs epoch: %d\n', 10*4 + 10 + 10 + 1, best);
fprintf('RMSE [MW]: tanító %.3f, validációs %.3f, teszt %.3f (lineáris regresszió: 4.542)\n', ...
    rmse_(y(ta), yh(ta)), rmse_(y(va), yh(va)), rmse_(y(te), yh(te)));
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); semilogy(1:5000, sy*Jt, 'b-', 1:5000, sy*Jv, 'r--', 'LineWidth', 1.1); grid on
xlabel('epoch'); ylabel('RMSE [MW]'); legend('tanító', 'validációs'); title('tanulási görbe'); ylim([3 30])
subplot(1, 2, 2); plot(y(te), yh(te), '.', 'MarkerSize', 4); hold on; plot([420 500], [420 500], 'k-'); grid on; axis square
xlabel('mért PE [MW]'); ylabel('becsült PE [MW]'); title('teszthalmaz')
abra_mentes(f1, 'k2_ch08_ccpp_nn', [15 6.5]);

%% 8.3. példa – túltanulás kis adathalmazon és a korai leállítás
% <<pelda3>>
kis = ta(1:60);  [P0, s] = mlp_init(4, 30, s);
[Pk, Jtk, Jvk, bk] = mlp_tanit(P0, Z(kis, :), yz(kis), Z(va, :), yz(va), 3000, 0.01);
Pv = mlp_tanit(P0, Z(kis, :), yz(kis), [], [], 3000, 0.01, 0);       % korai leállítás nélkül
Pr = mlp_tanit(P0, Z(kis, :), yz(kis), [], [], 3000, 0.01, 5);       % L2-regularizációval
r = @(P) [rmse_(y(kis), my + sy*mlp_elore(P, Z(kis, :))), rmse_(y(te), my + sy*mlp_elore(P, Z(te, :)))];
fprintf('4-30-1 háló (181 paraméter), 60 tanítóminta; RMSE [MW] (tanító / teszt):\n');
fprintf('  3000 epoch végén:            %.3f / %.3f\n', r(Pv));
fprintf('  korai leállítás (epoch %4d): %.3f / %.3f\n', bk, r(Pk));
fprintf('  L2-regularizáció (lambda = 5): %.3f / %.3f\n', r(Pr));
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
semilogy(1:3000, sy*Jtk, 'b-', 1:3000, sy*Jvk, 'r--', 'LineWidth', 1.1); hold on
plot(bk*[1 1], [1 100], 'k:'); grid on; xlabel('epoch'); ylabel('RMSE [MW]'); ylim([1 30])
legend('tanító (60 minta)', 'validációs', 'korai leállítás', 'Location', 'northeast')
abra_mentes(f2, 'k2_ch08_tultanulas', [12 6.5]);

%% 8.4. példa – dinamikus neurális soft sensor a debutanizerhez
% <<pelda4>>
B = readmatrix(fullfile(adat, 'debutanizer.csv'));  U = B(:, 1:7);  yb = B(:, 8);  nb = numel(yb);
kesl = [0 5 10 15 20];  F = [];
for l = kesl, F = [F, U(21 - l:nb - l, :)]; end %#ok<AGROW>
yy = yb(21:end);  h = floor(numel(yy)/2);  hv = floor(0.8*h);           % tanító: 1..hv, validáció: hv+1..h
mf = mean(F(1:hv, :));  sf = std(F(1:hv, :));  Fz = (F - mf)./sf;  m0 = mean(yy(1:hv));  s0 = std(yy(1:hv));
[P0, s] = mlp_init(35, 10, s);
[Pd, ~, ~, bd] = mlp_tanit(P0, Fz(1:hv, :), (yy(1:hv) - m0)/s0, Fz(hv + 1:h, :), (yy(hv + 1:h) - m0)/s0, 2000, 0.003, 50);
yd = m0 + s0*mlp_elore(Pd, Fz);
fprintf('35-10-1 háló (371 paraméter), legjobb epoch %d: tanító RMSE %.4f, teszt RMSE %.4f (lineáris: 0.1277, PLS: 0.1247)\n', ...
    bd, rmse_(yy(1:hv), yd(1:hv)), rmse_(yy(h + 1:end), yd(h + 1:end)));
% <<pelda4_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
g = @(x) 1./(1 + exp(-x));
xi = [-1 2 1 0.5];  Wa = [0.4 0.1 0.3 -0.2; 0.2 -0.5 0.6 0.3];  Wb = [0.5 0.3; -0.1 0.2];  wc = [0.2 0.25];
h1 = g(xi*Wa.');  h2 = g(h1*Wb.');  yo = g(h2*wc.');
fprintf('8.1: h1 = [%.4f %.4f], h2 = [%.4f %.4f], y = %.4f, hiba (0.5 - y)^2 = %.6f\n', h1, h2, yo, (0.5 - yo)^2);
fprintf('8.2: paraméterek: 4-10-1: %d, 35-10-1: %d, 400-25-10: %d, 4-30-30-1: %d\n', 4*10 + 10 + 10 + 1, 35*10 + 10 + 10 + 1, ...
    400*25 + 25 + 25*10 + 10, 4*30 + 30 + 30*30 + 30 + 30 + 1);
E = @(w) (2 - f(f(x*W1.')*w.'))^2;  O1 = f(x*W1.');  yo1 = f(O1*w2.');
ga = -2*(2 - yo1)*yo1*(1 - yo1)*O1;  gn = [(E(w2 + [1e-6 0]) - E(w2 - [1e-6 0]))/2e-6, (E(w2 + [0 1e-6]) - E(w2 - [0 1e-6]))/2e-6];
fprintf('8.3: dE/dw2 analitikusan [%.5f %.5f], numerikusan [%.5f %.5f]; egy lépés (eta = 0.5) után y = %.4f\n', ga, gn, ...
    f(O1*(w2 - 0.5*ga).'));
xs = [-1 0 2];
fprintf('8.4: x = -1, 0, 2: lépcső %s; tanh %s; szigmoid %s; ReLU %s\n', sprintf('%g ', double(xs >= 0)), ...
    sprintf('%.4f ', tanh(xs)), sprintf('%.4f ', g(xs)), sprintf('%g ', max(0, xs)));
fprintf('8.5: rejtett neuronok száma (1500 epoch): ');
for nh = [2 5 20]
    [Q0, s] = mlp_init(4, nh, s);  Q = mlp_tanit(Q0, Z(ta, :), yz(ta), Z(va, :), yz(va), 1500, 0.01);
    fprintf('%d: teszt RMSE %.3f; ', nh, rmse_(y(te), my + sy*mlp_elore(Q, Z(te, :))));
end
fprintf('\n');
