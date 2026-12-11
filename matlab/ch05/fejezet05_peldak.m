%% 5. fejezet – Nemlineáris dinamika: bifurkáció és káosz
% A könyv 5.1–5.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch05 mappából:
%   >> fejezet05_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

%% 5.1. példa – a logisztikus leképezés viselkedése különböző alfa mellett
% <<pelda1>>
alfak = [2.95 3.2 3.5 3.75];  n0 = 0.2;  N = 100;
for alfa = alfak
    n = logisztikus(alfa, n0, N);
    fprintf('alfa = %.2f: n* = %.4f, g''(n*) = %6.3f;  n_97..n_100 = %s\n', ...
        alfa, 1 - 1/alfa, 2 - alfa, sprintf('%.4f ', n(end-3:end)));
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
for i = 1:4
    alfa = alfak(i);  n = logisztikus(alfa, n0, N);
    subplot(2, 4, i); plot(0:N, n, '.-', 'MarkerSize', 6); grid on
    ylim([0 1]); xlabel('k'); ylabel('n_k'); title(sprintf('\\alpha = %.2f', alfa))
    subplot(2, 4, 4 + i); pokhalo(@(x) alfa*x.*(1 - x), n(1:60), [0 1]);
end
abra_mentes(f1, 'ch05_logisztikus', [17 9]);

%% 5.2. példa – bifurkációs diagram és Ljapunov-exponens
% <<pelda2>>
alfa = linspace(2.5, 4, 1501);  Natm = 500;  Nrajz = 200;
nb = zeros(Nrajz, numel(alfa));  lyap = zeros(size(alfa));
for j = 1:numel(alfa)
    n = logisztikus(alfa(j), 0.2, Natm + Nrajz);
    nb(:, j) = n(Natm+2:end);                              % az átmenet utáni értékek
    lyap(j) = mean(log(abs(alfa(j)*(1 - 2*n(Natm+1:end-1)))));
end
for a = [3.2 3.5 3.56 3.75 3.83]
    [~, j] = min(abs(alfa - a));
    fprintf('alfa = %.3f: %3d különböző érték, Ljapunov-exponens = %7.4f\n', ...
        alfa(j), numel(unique(round(1e5*nb(:, j))/1e5)), lyap(j));
end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
subplot(2,1,1); plot(repmat(alfa, Nrajz, 1), nb, 'k.', 'MarkerSize', 1); grid on
ylabel('n_k'); xlim([2.5 4])
subplot(2,1,2); plot(alfa, lyap, 'b', [2.5 4], [0 0], 'k--'); grid on
xlabel('\alpha'); ylabel('\Lambda'); xlim([2.5 4]); ylim([-1.5 1])
abra_mentes(f2, 'ch05_bifurkacio', [16 11], 'image');

%% 5.3. példa – a Lorenz-modell stacionárius állapotai és stabilitásuk
% <<pelda3>>
sigma = 10;  b = 8/3;
for r = [0.5 21 28]
    fprintf('r = %g\n', r);
    if r <= 1, xs = [0 0 0];
    else, c = sqrt(b*(r - 1)); xs = [0 0 0; c c r-1; -c -c r-1]; end
    for i = 1:size(xs, 1)
        lam = eig(lorenz_jacobi(xs(i,:), sigma, r, b));
        [~, idx] = sort(real(lam));  lam = lam(idx);
        fprintf('  x_s = %-26s sajátértékek %s\n', mat2str(xs(i,:), 4), mat2str(lam.', 4));
    end
end
% <<pelda3_vege>>

%% 5.4. példa – a Lorenz-modell szimulációja
% <<pelda4>>
esetek = {0.5, [0 1 0], 10;   21, [0 -1 0], 40;   21, [-20 10 8], 50;
          21, [-20 10 10], 50;  28, [0 1 0], 50};
for i = 1:size(esetek, 1)
    [r, x0, tv] = esetek{i, :};
    [t, x] = ode45(@(t,x) lorenz(t, x, sigma, r, b), [0 tv], x0, opts);
    if r < 28        % a kaotikus pálya végpontja számítógépenként eltér, ezért nem írjuk ki
        fprintf('r = %4.1f, x0 = %-12s t = %2d: x = %s\n', r, mat2str(x0), tv, mat2str(x(end,:), 3));
    end
    T{i} = t;  X{i} = x;                                    %#ok<SAGROW>
end
% érzékenység a kezdeti feltételre (r = 28): két, 1e-8-nal eltérő kezdőpont
[t1, xa] = ode45(@(t,x) lorenz(t, x, sigma, 28, b), 0:0.01:40, [0 1 0], opts);
[~,  xb] = ode45(@(t,x) lorenz(t, x, sigma, 28, b), 0:0.01:40, [1e-8 1 0], opts);
d = sqrt(sum((xa - xb).^2, 2));
k1 = find(d > 1, 1);
fprintf('r = 28: a két pálya távolsága t = %.2f-nél éri el az 1-et\n', t1(k1));
% <<pelda4_vege>>
f3 = figure('Visible', 'off');
for i = 1:4
    subplot(2, 4, i); plot(T{i}, X{i}, 'LineWidth', 1); grid on; xlabel('t')
    title(sprintf('r = %g, x_0 = %s', esetek{i,1}, mat2str(esetek{i,2})), 'FontSize', 8)
    if i == 1, ylabel('x_1, x_2, x_3'); legend('x_1', 'x_2', 'x_3', 'Location', 'east'); end
    subplot(2, 4, 4 + i); plot(X{i}(:,1), X{i}(:,3), 'LineWidth', 0.8); grid on
    xlabel('x_1'); ylabel('x_3')
end
abra_mentes(f3, 'ch05_lorenz', [17 9]);
f4 = figure('Visible', 'off');
subplot(1,2,1); plot3(X{5}(:,1), X{5}(:,2), X{5}(:,3), 'LineWidth', 0.6); grid on
xlabel('x_1'); ylabel('x_2'); zlabel('x_3'); view(35, 20)
subplot(1,2,2); semilogy(t1, d, 'LineWidth', 1); grid on
xlabel('t'); ylabel('|x_a - x_b|'); ylim([1e-10 1e2])
abra_mentes(f4, 'ch05_lorenz28', [16 7], 'image');

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 5.1. feladat – a 2-ciklus
alfa = 3.2;
n12 = ((alfa + 1) + [-1 1]*sqrt((alfa + 1)*(alfa - 3)))/(2*alfa);
n = logisztikus(alfa, 0.2, 1000);
fprintf('5.1: alfa = 3,2: 2-ciklus %s (iterálva %s);  szorzat g''g'' = %.4f;  stabil 3 < alfa < %.4f\n', ...
    mat2str(n12, 4), mat2str(sort(n(end-1:end)).', 4), alfa^2*prod(1 - 2*n12), 1 + sqrt(6));
% 5.2. feladat – a Ljapunov-exponens
for a = [3.5 3.75]
    n = logisztikus(a, 0.2, 100500);
    fprintf('5.2: alfa = %.2f: Ljapunov-exponens = %.4f\n', a, mean(log(abs(a*(1 - 2*n(501:end-1))))));
end
% 5.3. feladat – a Lorenz-modell Hopf-pontja
maxre = @(r) max(real(eig(lorenz_jacobi([sqrt(b*(r-1)) sqrt(b*(r-1)) r-1], sigma, r, b))));
rH = fzero(maxre, [20 30]);
fprintf('5.3: Hopf-pont: r_H = %.4f (képlet: %.4f)\n', rH, sigma*(sigma + b + 3)/(sigma - b - 1));
% 5.4. feladat – a legnagyobb Ljapunov-exponens (Benettin-módszer: újranormálás 1 időegységenként)
d0 = 1e-8;  xa = [0 1 0];  xb = xa + [d0 0 0];  S = 0;  M = 200;
[~, x] = ode45(@(t,x) lorenz(t, x, sigma, 28, b), [0 10], xa, opts);  xa = x(end,:);  xb = xa + [d0 0 0];
for m = 1:M
    [~, x] = ode45(@(t,x) lorenz(t, x, sigma, 28, b), [0 1], xa, opts);  xa = x(end,:);
    [~, x] = ode45(@(t,x) lorenz(t, x, sigma, 28, b), [0 1], xb, opts);  xb = x(end,:);
    dm = norm(xb - xa);  S = S + log(dm/d0);
    xb = xa + (xb - xa)*d0/dm;                               % visszaállítás d0 távolságra
end
fprintf('5.4: legnagyobb Ljapunov-exponens (r = 28, %d időegység): %.2f, ln 2/Lambda = %.2f\n', M, S/M, log(2)/(S/M));
% 5.5. feladat – a logisztikus differenciálegyenlet explicit Euler-megoldása
rr = 1;  K = 1;
for h = [0.5 1.5 2.2 2.7]
    n = zeros(201, 1);  n(1) = 0.1;
    for k = 1:200, n(k+1) = n(k) + h*rr*n(k)*(1 - n(k)/K); end
    v = unique(round(1e4*n(end-31:end))/1e4).';
    if numel(v) > 8, txt = sprintf('%d különböző érték', numel(v)); else, txt = mat2str(v); end
    fprintf('5.5: h = %.1f (alfa = %.1f): k > 168: %s\n', h, 1 + rr*h, txt);
end
