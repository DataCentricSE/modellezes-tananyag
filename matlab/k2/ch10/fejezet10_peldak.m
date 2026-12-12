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

%% 10.2. példa – katalizátorregenerálás ütemezése értékiterációval
% <<pelda2>>
[Vk2, polk, Qk] = katalizator_mdp(0.95, 500);
fprintf('állapot      Q(üzemel)  Q(regenerál)   V*      döntés\n');
nevk = {'friss', 'enyhén', 'erősen', 'kimerült'};  dont = {'üzemel', 'regenerál'};
for i = 1:4, fprintf('%-10s %10.2f %12.2f %8.2f   %s\n', nevk{i}, Qk(i, :), Vk2(i), dont{polk(i)}); end
Vs = katalizator_mdp(0.95, 500, [1 1 1 1]);  Vu = katalizator_mdp(0.95, 500, [1 1 1 2]);  Vg = katalizator_mdp(0.95, 500, [1 2 2 2]);
fprintf('V(friss): soha nem regenerál %.2f; csak kimerülten %.2f; már enyhe romlásnál %.2f; optimális %.2f\n', Vs(1), Vu(1), Vg(1), Vk2(1));
% <<pelda2_vege>>

%% 10.3. példa – Q-tanulás a CSTR hőmérséklet-szabályozására
% <<pelda3>>
Q = zeros(7, 5);  s = 99;  Jtan = zeros(300, 1);   % (a) alapágens: 7 hibasáv, 5 akció
for ep = 1:300
    [Jtan(ep), ~, ~, Q, s] = szabalyozas_epizod(Q, 'tanul', [0.1 0.9 0.1], s);
end
[~, pol] = max(Q, [], 2);  akc = [-4 -2 0 2 4];
fprintf('(a) tanítás: átlagos J az első 20 epizódban %.3f, az utolsó 20-ban %.3f\n', mean(Jtan(1:20)), mean(Jtan(end-19:end)));
fprintf('megtanult stratégia (T - Tsp sáv -> Tc - 330 K): %s\n', sprintf('%+d ', akc(pol)));
% (b) bővített ágens: az állapot része a mért zavarás (Tf, 3 K-es sávok), 25 akció (0,5 K felbontás)
bov = struct('hatar', [-3 -1.5 -0.5 0.5 1.5 3], 'zhatar', -12:3:12, 'akc', -6:0.5:6);
Q2 = zeros(70, 25);  s = 99;  nep = 2000;  Jtan2 = zeros(nep, 1);
for ep = 1:nep
    epsz = max(0.02, 0.3*(1 - (ep - 1)/(0.8*nep)));                      % csökkenő felfedezés
    [Jtan2(ep), ~, ~, Q2, s] = szabalyozas_epizod(Q2, 'tanul', [0.1 0.9 epsz], s, bov);
end
[~, pol2] = max(Q2, [], 2);  P2 = reshape(bov.akc(pol2), 10, 7).';      % sorok: hibasáv, oszlopok: Tf-sáv
fprintf('(b) tanítás: átlagos J az első 20 epizódban %.3f, az utolsó 20-ban %.3f\n', mean(Jtan2(1:20)), mean(Jtan2(end-19:end)));
fprintf('(b) stratégia a -0,5..0,5 K hibasávban, Tf-sávonként (Tc - 330 K): %s\n', sprintf('%+.1f ', P2(4, :)));
Kpr = [0 0.1 0.2 0.3];  Kir = [0.2 0.3 0.4 0.5];  Jh = zeros(4, 4);       % a PI-szabályozó hangolása külön zavarássorozaton
for i = 1:4, for j = 1:4
    st = 777;  for ep = 1:20, [Je, ~, ~, ~, st] = szabalyozas_epizod([], 'PI', [Kpr(i) Kir(j)], st);  Jh(i, j) = Jh(i, j) + Je/20; end
end, end
[~, ih] = min(Jh(:));  [i, j] = ind2sub([4 4], ih);  Kpi = [Kpr(i) Kir(j)];
fprintf('PI-hangolás (rácskeresés, külön zavarások): Kp = %.1f, Ki = %.1f\n', Kpi);
mod5 = {'nincs', 'P', 'PI', 'moho', 'moho'};  par5 = {0, 0.5, Kpi, 0, 0};  Jt = zeros(20, 5);
nev = {'nincs szabályozás', 'P-szabályozó (Kp = 0,5)', 'PI-szabályozó (hangolt)', 'Q-tanulás (a): 7 állapot, 5 akció', 'Q-tanulás (b): 70 állapot, 25 akció'};
for i = 1:5
    st = 5000;                                     % azonos zavarások minden esetben
    for ep = 1:20
        if i == 5, [Jt(ep, i), ~, ~, ~, st] = szabalyozas_epizod(Q2, 'moho', 0, st, bov);
        else, [Jt(ep, i), ~, ~, ~, st] = szabalyozas_epizod(Q, mod5{i}, par5{i}, st); end
    end
    fprintf('%-36s átlagos négyzetes eltérés %.3f K^2\n', nev{i}, mean(Jt(:, i)));
end
% <<pelda3_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); semilogy(10.5:290.5, conv(Jtan, ones(20, 1)/20, 'valid'), 'b-', 10.5:nep - 9.5, conv(Jtan2, ones(20, 1)/20, 'valid'), 'r-', 'LineWidth', 1.2); grid on
xlabel('epizód'); ylabel('J [K^2] (20 epizód átlaga)'); title('tanulási görbe'); ylim([1 200]); legend('(a) alap', '(b) bővített', 'Location', 'northeast')
subplot(1, 2, 2); st = 5000;
[~, T0] = szabalyozas_epizod(Q, 'nincs', 0, st);  [~, Tp] = szabalyozas_epizod(Q, 'PI', Kpi, st);
[~, Tq] = szabalyozas_epizod(Q, 'moho', 0, st);  [~, Tq2] = szabalyozas_epizod(Q2, 'moho', 0, st, bov);
tt = 0.5*(1:100);  plot(tt, T0, 'k-', tt, Tp, 'g-', tt, Tq, 'b-', tt, Tq2, 'r-', 'LineWidth', 1.1); hold on; plot([0 50], [344.1 344.1], 'k:')
grid on; xlabel('idő [min]'); ylabel('T [K]'); legend('nincs', 'PI', 'Q (a)', 'Q (b)', 'Location', 'best'); title('egy tesztepizód')
abra_mentes(f1, 'k2_ch10_qtanulas', [16 6.5]);
f2 = figure('Visible', 'off');
imagesc(1:10, 1:7, P2); colorbar; xlabel('a betáplálás hőmérsékletének sávja (hideg \rightarrow meleg)'); ylabel('T - T_{sp} sáv (hideg \rightarrow meleg)')
title('megtanult stratégia: T_c - 330 K');
abra_mentes(f2, 'k2_ch10_strategia', [10 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
r = [-1 -1 -1 10];  G = @(g) sum(g.^(0:3).*r);
fprintf('10.1: G (gamma = 1) = %g, G (gamma = 0.9) = %.3f, G (gamma = 0.5) = %.3f\n', G(1), G(0.9), G(0.5));
fprintf('10.2: V2(1,2) = %.4f, V2(1,3) = %.4f, V3(1,2) = %.4f, V3(1,3) = %.4f\n', Vk(1, 2, 2), Vk(1, 3, 2), Vk(1, 2, 3), Vk(1, 3, 3));
fprintf('10.3: epszilon = 0.1, 5 akció: a mohó akció valószínűsége %.3f, egy adott másiké %.3f\n', 1 - 0.1 + 0.1/5, 0.1/5);
fprintf('10.4: Q-frissítés: Q = 0 + 0.5*(-1 + 0.9*(-2) - 0) = %.2f\n', 0.5*(-1 + 0.9*(-2)));
fprintf('10.5: diszkontált végtelen sor: -1/(1 - gamma), gamma = 0.9: %.1f; gamma = 0.99: %.1f\n', -1/(1 - 0.9), -1/(1 - 0.99));
