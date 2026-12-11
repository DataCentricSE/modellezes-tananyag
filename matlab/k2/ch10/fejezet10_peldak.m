%% II. kötet, 10. fejezet – Megerősítéses tanulás
% Futtatás a matlab/k2/ch10 mappából:  >> fejezet10_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch05'));   % pm_egyenletes

%% 10.1. példa – dinamikus programozás a rácsvilágon
% <<pelda1>>
[V, Vk] = racsvilag('ertekeles', 1000);
for k = 1:3, fprintf('véletlen stratégia, V%d: %s\n', k, sprintf('%6.2f', Vk(:, :, k).')); end
fprintf('véletlen stratégia, konvergált V:\n');
for i = 1:4, fprintf('  %s\n', sprintf('%6.1f', V(i, :))); end
[Vo, Vok] = racsvilag('ertekiteracio', 10);
fprintf('értékiteráció, optimális V:\n');
for i = 1:4, fprintf('  %s\n', sprintf('%6.1f', Vo(i, :))); end
% <<pelda1_vege>>

%% 10.2. példa – Q-tanulás a CSTR hőmérséklet-szabályozására
% <<pelda2>>
Q = zeros(7, 5);  s = 99;  Jtan = zeros(300, 1);
for ep = 1:300
    [Jtan(ep), ~, ~, Q, s] = szabalyozas_epizod(Q, 'tanul', [0.1 0.9 0.1], s);
end
[~, pol] = max(Q, [], 2);  akc = [-4 -2 0 2 4];
fprintf('tanítás: átlagos J az első 20 epizódban %.3f, az utolsó 20-ban %.3f\n', mean(Jtan(1:20)), mean(Jtan(end-19:end)));
fprintf('megtanult stratégia (T - Tsp sáv -> Tc - 330 K):\n');
sav = {'< -3', '-3..-1,5', '-1,5..-0,5', '-0,5..0,5', '0,5..1,5', '1,5..3', '> 3'};
for i = 1:7, fprintf('  %-11s %+3d\n', sav{i}, akc(pol(i))); end
mod3 = {'nincs', 'P', 'moho'};  nev = {'nincs szabályozás', 'P-szabályozó (Kp = 0,5)', 'Q-tanulás (mohó)'};  Jt = zeros(20, 3);
for i = 1:3
    st = 5000;                                     % azonos zavarások mindhárom esetben
    for ep = 1:20, [Jt(ep, i), ~, ~, ~, st] = szabalyozas_epizod(Q, mod3{i}, 0.5, st); end
    fprintf('%-26s átlagos négyzetes eltérés %.3f K^2\n', nev{i}, mean(Jt(:, i)));
end
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); plot(1:300, Jtan, '.', 'Color', [0.6 0.6 0.6]); hold on
plot(10.5:290.5, conv(Jtan, ones(20, 1)/20, 'valid'), 'b-', 'LineWidth', 1.3); grid on
xlabel('epizód'); ylabel('J [K^2]'); title('tanulási görbe'); ylim([0 15])
subplot(1, 2, 2); st = 5000;
[~, T0] = szabalyozas_epizod(Q, 'nincs', 0, st);  [~, Tp] = szabalyozas_epizod(Q, 'P', 0.5, st);  [~, Tq, Tcq] = szabalyozas_epizod(Q, 'moho', 0, st);
tt = 0.5*(1:100);  plot(tt, T0, 'k-', tt, Tp, 'g-', tt, Tq, 'b-', 'LineWidth', 1.1); hold on; plot([0 50], [344.1 344.1], 'r:')
grid on; xlabel('idő [min]'); ylabel('T [K]'); legend('nincs', 'P', 'Q-tanulás', 'Location', 'best'); title('egy tesztepizód')
abra_mentes(f1, 'k2_ch10_qtanulas', [15 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
r = [-1 -1 -1 10];  G = @(g) sum(g.^(0:3).*r);
fprintf('10.1: G (gamma = 1) = %g, G (gamma = 0.9) = %.3f, G (gamma = 0.5) = %.3f\n', G(1), G(0.9), G(0.5));
fprintf('10.2: V2(1,2) = %.4f, V2(1,3) = %.4f, V3(1,2) = %.4f, V3(1,3) = %.4f\n', Vk(1, 2, 2), Vk(1, 3, 2), Vk(1, 2, 3), Vk(1, 3, 3));
fprintf('10.3: epszilon = 0.1, 5 akció: a mohó akció valószínűsége %.3f, egy adott másiké %.3f\n', 1 - 0.1 + 0.1/5, 0.1/5);
fprintf('10.4: Q-frissítés: Q = 0 + 0.5*(-1 + 0.9*(-2) - 0) = %.2f\n', 0.5*(-1 + 0.9*(-2)));
fprintf('10.5: diszkontált végtelen sor: -1/(1 - gamma), gamma = 0.9: %.1f; gamma = 0.99: %.1f\n', -1/(1 - 0.9), -1/(1 - 0.99));
