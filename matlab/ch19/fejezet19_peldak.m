%% 19. fejezet – Háromfázisú reaktorok
% A könyv 19.1–19.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch19 mappából:
%   >> fejezet19_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));  addpath(fullfile('..', 'ch10'));   % hatasossag.m
p = haromfazis_parameterek();

%% 19.1. példa – LHHW-sebesség: telítődés A-ban
% <<pelda1>>
cA = [1 10 100 1000];  cO = 1;
for K = [0.001 0.01 0.1]
    r = p.k*cA./(1 + K*cA)*cO;
    fprintf('K = %5.3f m3/mol: r = %s mol/(m3 s);  r_max = k/K = %.1f\n', K, sprintf('%7.3f ', r), p.k/K*cO);
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
cs = logspace(-1, 4, 200);
for K = [0.001 0.01 0.1]
    loglog(cs, p.k*cs./(1 + K*cs), 'LineWidth', 1.6); hold on
end
grid on; xlabel('c_A [mol/m^3]'); ylabel('r/c_{O_2} [1/s]'); ylim([1e-3 100])
legend('K = 0,001', 'K = 0,01', 'K = 0,1', 'Location', 'northwest')
abra_mentes(f1, 'ch19_lhhw', [10 7]);

%% 19.2. példa – soros ellenállások a reaktor bemeneténél
% <<pelda2>>
cstar = p.H*p.cG0;
[J0, eta0, ~, Rs] = helyi_sebesseg(cstar, p.cA0, p);
kv = p.k*p.cA0/(1 + p.K*p.cA0);
fprintf('c* = %.2f mol/m3, kv = %.3f 1/s, Thiele = %.1f, eta = %.4f\n', cstar, kv, p.R*sqrt(kv/p.De), eta0);
Rteljes = [1/p.bLaL, Rs];  arany = 100*Rteljes/sum(Rteljes);
fprintf('ellenállások [s]: gáz-foly. %.1f, foly.-szil. %.1f, szemcse %.1f  (%.0f / %.0f / %.0f %%)\n', ...
    Rteljes, arany);
fprintf('eredő sebesség: %.4f mol/(m3 s)\n', cstar/sum(Rteljes));
% <<pelda2_vege>>

%% 19.3. példa – csörgedező ágyas reaktor profiljai
% <<pelda3>>
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[z, Y] = ode45(@(z, y) csorgedezo_agy(z, y, p), linspace(0, p.LR, 301), [p.cG0; 0; p.cA0], opt);
XA = 1 - Y(end, 3)/p.cA0;
fprintf('kilépés: cGO = %.2f mol/m3 (%.1f %% O2 fogyott), cLO = %.3f mol/m3\n', ...
    Y(end, 1), 100*(1 - Y(end, 1)/p.cG0), Y(end, 2));
fprintf('         cLA = %.2f mol/m3, X_A = %.3f\n', Y(end, 3), XA);
fprintf('a kilépő folyadék O2-telítettsége: c_LO/c* = %.0f %%\n', 100*Y(end, 2)/(p.H*Y(end, 1)));
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
subplot(1, 2, 1); plot(z, Y(:, 2), 'b', z, p.H*Y(:, 1), 'r--', 'LineWidth', 1.6); grid on
xlabel('z [m]'); ylabel('c_{O_2} [mol/m^3]'); legend('folyadék', 'c^* = H c_G', 'Location', 'east')
subplot(1, 2, 2); plot(z, Y(:, 3), 'k', 'LineWidth', 1.6); grid on
xlabel('z [m]'); ylabel('c_A [mol/m^3]')
abra_mentes(f2, 'ch19_csorgedezo', [16 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
for R = [0.5 1.5 3]*1e-3
    phi = R*sqrt(kv/p.De);
    fprintf('19.1: R = %.1f mm: Thiele = %.1f, eta = %.4f (3/Thiele-közelítés %.4f)\n', R*1e3, phi, ...
        hatasossag(phi, 'gomb'), 3/phi);
end
fprintf('19.2: a félmaximális sebesség cA = 1/K = %.0f mol/m3-nél\n', 1/p.K);
p3 = p;  p3.R = 0.5e-3;
[~, Y3] = ode45(@(z, y) csorgedezo_agy(z, y, p3), [0 p.LR], [p.cG0; 0; p.cA0], opt);
fprintf('19.3: R = 0,5 mm: X_A = %.3f (R = 1,5 mm: %.3f)\n', 1 - Y3(end, 3)/p.cA0, XA);
p4 = p;  p4.bLaL = 2*p.bLaL;
[~, Y4] = ode45(@(z, y) csorgedezo_agy(z, y, p4), [0 p.LR], [p.cG0; 0; p.cA0], opt);
fprintf('19.4: kétszeres beta_L a_L: X_A = %.3f\n', 1 - Y4(end, 3)/p.cA0);
[z5, Y5] = ode45(@(z, y) csorgedezo_agy(z, y, p), linspace(0, 20, 2001), [p.cG0; 0; p.cA0], opt);
X5 = 1 - Y5(:, 3)/p.cA0;  i = find(X5 >= 0.9, 1);
Lkell = z5(i-1) + (0.9 - X5(i-1))/(X5(i) - X5(i-1))*(z5(i) - z5(i-1));
fprintf('19.5: 90 %%-os konverzióhoz szükséges ágymagasság: %.2f m\n', Lkell);
