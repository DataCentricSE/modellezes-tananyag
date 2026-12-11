%% 11. fejezet – Szemcsehalmazok és a populációs mérleg
% A könyv 11.1–11.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch11 mappából:
%   >> fejezet11_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));
mom = @(L, n, j) sum(L.^j.*n)*(L(2) - L(1));      % j-edik momentum (középpontszabály)

%% 11.1. példa – szakaszos kristályosítás: növekedés és nukleáció
% <<pelda1>>
dL = 1;  L = (dL/2:dL:400).';                        % µm, rácsközéppontok
N0 = 1e4;  n0 = N0/(10*sqrt(2*pi))*exp(-(L - 100).^2/(2*10^2));   % beoltókristályok, 1/(L µm)
p = struct('G', 2, 'B0', 500, 'dL', dL, 'dt', 0.25, 'tveg', 60, 'tau', Inf);   % µm/min, 1/(L min)
[n, t] = pbe_upwind(n0, p);
mu = arrayfun(@(j) mom(L, n, j), 0:3);
mu0_0 = mom(L, n0, 0);  mu1_0 = mom(L, n0, 1);
mu_an = [mu0_0 + p.B0*t, mu1_0 + p.G*(mu0_0*t + p.B0*t^2/2)];  % a momentumegyenletek megoldása
fprintf('t = %g min: mu0 = %.1f 1/L (momentumegyenlet %.1f)\n             mu1 = %.4g µm/L (momentumegyenlet %.4g)\n', ...
    t, mu(1), mu_an(1), mu(2), mu_an(2));
fprintf('beoltókristályok átlagmérete: %.2f µm (100 + G t = %.0f µm)\n', ...
    mom(L(L > 150), n(L > 150), 1)/mom(L(L > 150), n(L > 150), 0), 100 + p.G*t);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
plot(L, n0, 'k--', 'LineWidth', 1.2); hold on
for tv = [20 40 60]
    p.tveg = tv;  plot(L, pbe_upwind(n0, p), 'LineWidth', 1.5);
end
grid on; xlabel('L [\mum]'); ylabel('n [1/(L \mum)]'); xlim([0 300])
legend('t = 0', 't = 20 min', 't = 40 min', 't = 60 min')
abra_mentes(f1, 'ch11_kristalyositas', [12 7]);

%% 11.2. példa – folyamatos, tökéletesen kevert kristályosító (MSMPR)
% <<pelda2>>
tau = 30;  G = 2;  B0 = 500;                       % min, µm/min, 1/(L min)
p2 = struct('G', G, 'B0', B0, 'dL', 1, 'dt', 0.25, 'tveg', 300, 'tau', tau);
L2 = (0.5:1:600).';
n2 = pbe_upwind(zeros(size(L2)), p2);              % üres kristályosítóból indulva, 10 tau-ig
nan_ = B0/G*exp(-L2/(G*tau));                      % stacionárius analitikus megoldás
fprintf('n(0): numerikus %.2f, analitikus %.2f 1/(L µm)\nmu0:  numerikus %.0f, analitikus %.0f 1/L\n', ...
    n2(1), nan_(1), mom(L2, n2, 0), B0*tau);
m3 = L2.^3.*n2;  [~, kD] = max(m3);
fprintf('L_D = %.1f µm (3 G tau = %.0f µm);  átlagméret mu1/mu0 = %.2f µm\n', ...
    L2(kD), 3*G*tau, mom(L2, n2, 1)/mom(L2, n2, 0));
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
subplot(1,2,1); semilogy(L2, n2, 'b', L2, nan_, 'r--', 'LineWidth', 1.5); grid on
xlabel('L [\mum]'); ylabel('n [1/(L \mum)]'); legend('numerikus (10\tau)', 'analitikus'); ylim([1e-2 1e3])
subplot(1,2,2); plot(L2, m3/max(m3), 'LineWidth', 1.5); grid on
xlabel('L [\mum]'); ylabel('L^3 n (normált)'); xline_ = 3*G*tau; hold on; plot([xline_ xline_], [0 1], 'k--')
abra_mentes(f2, 'ch11_msmpr', [16 7]);

%% 11.3. példa – aggregáció: Smoluchowski-egyenlet állandó magfüggvénnyel
% <<pelda3>>
K = 300;  beta = 1;  nk0 = [1; zeros(K-1, 1)];     % kezdetben csak elemi részecskék (N0 = 1)
[tt, nk] = ode45(@(t, n) smoluchowski(t, n, beta), [0 2 5 10], nk0, odeset('RelTol', 1e-9, 'AbsTol', 1e-12));
for i = 2:numel(tt)
    T = beta*tt(i)/2;  k = (1:K).';
    nan3 = (T/(1 + T)).^(k - 1)/(1 + T)^2;
    fprintf('t = %4.1f: N = %.5f (an. %.5f), össztömeg %.6f, max. hiba %.1e\n', ...
        tt(i), sum(nk(i,:)), 1/(1 + T), (1:K)*nk(i,:).', max(abs(nk(i,:).' - nan3)));
end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
semilogy(1:40, nk(2:end, 1:40), 'o-', 'MarkerSize', 3, 'LineWidth', 1.1); grid on
xlabel('k (elemi részecskék száma)'); ylabel('n_k / N_0'); ylim([1e-5 1])
legend('t = 2', 't = 5', 't = 10', 'Location', 'northeast')
abra_mentes(f3, 'ch11_aggregacio', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 11.1. feladat – az MSMPR momentumai
n00 = B0/G;  Lt = G*tau;
fprintf('11.1: mu0 = %.0f 1/L, mu1 = %.4g µm/L, mu3 = %.4g µm^3/L, átlag %.0f µm, L_D = %.0f µm\n', ...
    n00*Lt, n00*Lt^2, 6*n00*Lt^4, Lt, 3*Lt);
% 11.2. feladat – numerikus diffúzió: a beoltókristályok szórása tiszta növekedésnél
for dLx = [1 5]
    Lx = (dLx/2:dLx:400).';  nx0 = N0/(10*sqrt(2*pi))*exp(-(Lx - 100).^2/(2*10^2));
    for Cx = [0.5 1]
        px = struct('G', 2, 'B0', 0, 'dL', dLx, 'dt', Cx*dLx/2, 'tveg', 60, 'tau', Inf);
        nx = pbe_upwind(nx0, px);
        m0 = mom(Lx, nx, 0);  m1 = mom(Lx, nx, 1)/m0;  s = sqrt(mom(Lx, nx, 2)/m0 - m1^2);
        fprintf('11.2: dL = %d µm, Courant = %.1f: átlag %.2f µm, szórás %.2f µm\n', dLx, Cx, m1, s);
    end
end
% 11.3. feladat – a részecskeszám feleződése aggregációnál
fprintf('11.3: t_1/2 = 2/(beta N0) = %.1f\n', 2/(beta*1));
% 11.4. feladat – kristálytömeg az MSMPR-ben (kv = 0,52, rho = 2,66 g/cm3)
kv = 0.52;  rho = 2.66e-12;                       % g/µm3
mk = kv*rho*6*n00*Lt^4;
fprintf('11.4: kristálytömeg = %.4f g/L;  10 g/L-hez B0 = %.3g 1/(L min) kell\n', mk, B0*10/mk);
% 11.5. feladat – kettéhasadás állandó sebességgel
S = 0.05;                                          % 1/min
fprintf('11.5: a szám megduplázódik t = ln2/S = %.1f min alatt; a térfogat-momentum állandó\n', log(2)/S);
