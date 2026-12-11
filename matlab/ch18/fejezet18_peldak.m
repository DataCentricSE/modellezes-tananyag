%% 18. fejezet – Gáz–szilárd reaktorok
% A könyv 18.1–18.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch18 mappából:
%   >> fejezet18_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 18.1. példa – fogyó szénszemcse kiégése: film és felületi reakció
% <<pelda1>>
rhoB = 2000/0.012;                         % szén moláris sűrűsége [mol/m3]
Rg = 8.314;  p = 101325;  yO2 = 0.21;
kfel = @(T) 1e5*exp(-18000./T);            % felületi sebességi együttható [m/s] (szemléltető)
Dg = @(T) 2e-5*(T/300).^1.75;              % O2 diffúziós tényezője [m2/s]
% Sh = 2 (kis szemcse): dr/dt = -(cA/rhoB)/(r/D + 1/k)  ->  tau = rhoB/cA (R^2/(2D) + R/k)
Rlista = [10 50 200 1000]*1e-6;
for T = [1200 1800]
    cA = yO2*p/(Rg*T);
    tf = rhoB*Rlista.^2/(2*Dg(T)*cA);  tr = rhoB*Rlista/(kfel(T)*cA);
    fprintf('T = %d K: cA = %.2f mol/m3, k = %.3g m/s, D = %.2e m2/s\n', T, cA, kfel(T), Dg(T));
    for i = 1:numel(Rlista)
        fprintf('   R = %4.0f µm: tau = %8.3f s  (film %5.1f %%, reakció %5.1f %%)\n', Rlista(i)*1e6, ...
            tf(i) + tr(i), 100*tf(i)/(tf(i) + tr(i)), 100*tr(i)/(tf(i) + tr(i)));
    end
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
Rs = logspace(-6, -2.5, 200);
for T = [1200 1800]
    cA = yO2*p/(Rg*T);
    loglog(Rs*1e6, rhoB/cA*(Rs.^2/(2*Dg(T)) + Rs/kfel(T)), 'LineWidth', 1.6); hold on
end
cA = yO2*p/(Rg*1200);
loglog(Rs*1e6, rhoB/cA*Rs.^2/(2*Dg(1200)), 'k:', Rs*1e6, rhoB/cA*Rs/kfel(1200), 'k--', 'LineWidth', 1)
grid on; xlabel('R [µm]'); ylabel('\tau [s]'); ylim([1e-4 1e4])
legend('T = 1200 K', 'T = 1800 K', 'csak film (1200 K)', 'csak reakció (1200 K)', 'Location', 'northwest')
abra_mentes(f1, 'ch18_kieges', [10 7.5]);

%% 18.2. példa – szemcsehalmaz konverziója dugattyús és kevert berendezésben
% <<pelda2>>
phi = [0.3 0.4 0.3];  tau = [5 10 20];  tatl = 8;     % -, min, min (reakció a meghatározó)
Xd = reaktor_konverzio(tatl, tau, phi, 'reakcio', Inf);
Xt = reaktor_konverzio(tatl, tau, phi, 'reakcio', 1);
fprintf('dugattyús: X = %.3f;  TKE: X = %.3f\n', Xd, Xt);
for N = [2 5 20]
    fprintf('   %2d tagú kaszkád: X = %.3f\n', N, reaktor_konverzio(tatl, tau, phi, 'reakcio', N));
end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
ts = linspace(0.5, 40, 80);  Xs = zeros(numel(ts), 3);  Nl = [Inf 5 1];
for j = 1:3
    for i = 1:numel(ts), Xs(i, j) = reaktor_konverzio(ts(i), tau, phi, 'reakcio', Nl(j)); end
end
plot(ts, Xs, 'LineWidth', 1.6); grid on; xlabel('átlagos tartózkodási idő [min]'); ylabel('X')
legend('dugattyús', '5 TKE', 'TKE', 'Location', 'southeast'); ylim([0 1])
abra_mentes(f2, 'ch18_halmaz', [10 7]);

%% 18.3. példa – a meghatározó részfolyamat hatása kevert berendezésben
% <<pelda3>>
rez = {'film', 'hamu', 'reakcio'};
fprintf('egyforma szemcsék, tatl/tau:      0.5     1.0     2.0     5.0\n');
for j = 1:3
    Xd = arrayfun(@(r) reaktor_konverzio(r, 1, 1, rez{j}, Inf), [0.5 1 2 5]);
    Xt = arrayfun(@(r) reaktor_konverzio(r, 1, 1, rez{j}, 1), [0.5 1 2 5]);
    fprintf('%-8s dugattyús 1-X:          %.4f  %.4f  %.4f  %.4f\n', rez{j}, 1 - Xd);
    fprintf('%-8s TKE       1-X:          %.4f  %.4f  %.4f  %.4f\n', rez{j}, 1 - Xt);
end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
r = logspace(-1, 2, 60);  stil = {'b', 'r--', 'k-.'};
for j = 1:3
    loglog(r, 1 - arrayfun(@(x) reaktor_konverzio(x, 1, 1, rez{j}, 1), r), stil{j}, 'LineWidth', 1.6); hold on
end
grid on; xlabel('t_{átl}/\tau'); ylabel('1 - X'); ylim([1e-3 1])
legend('gázfilm', 'hamuréteg', 'reakció', 'Location', 'southwest')
abra_mentes(f3, 'ch18_tke', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
T = 1200;  cA = yO2*p/(Rg*T);  R = 100e-6;
tf = rhoB*R^2/(2*Dg(T)*cA);  tr = rhoB*R/(kfel(T)*cA);
fprintf('18.1: R = 100 µm, 1200 K: tau_film = %.3f s, tau_reakció = %.3f s; R* = 2D/k = %.0f µm\n', ...
    tf, tr, 2*Dg(T)/kfel(T)*1e6);
X99 = fzero(@(x) reaktor_konverzio(x, tau, phi, 'reakcio', 1) - 0.99, [10 5000]);
fprintf('18.2: dugattyús teljes konverzió: tatl = %d min; TKE 99 %%-hoz: tatl = %.0f min\n', max(tau), X99);
for j = 1:3                                  % nagy tatl/tau: 1-X ~ (1/tatl) integrál (1-X(t)) dt
    kozel = [1/2 1/5 1/4];
    fprintf('18.3: %-8s tatl/tau = 5: pontos 1-X = %.4f, közelítés %.4f\n', rez{j}, ...
        1 - reaktor_konverzio(5, 1, 1, rez{j}, 1), kozel(j)/5);
end
X95 = fzero(@(x) reaktor_konverzio(x, tau, phi, 'reakcio', 1) - 0.95, [5 500]);
fprintf('18.4: TKE 95 %%-hoz: tatl = %.1f min\n', X95);
fprintf('18.5: fogyó szemcse / állandó méretű szemcse (film, Sh = 2) teljes idő aránya: %.2f\n', ...
    (rhoB*R^2/(2*Dg(T)*cA))/(rhoB*R/(3*(Dg(T)/R)*cA)));
