%% 20. fejezet – Polimerizációs reaktorok modellezése
% A könyv 20.1–20.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch20 mappából:
%   >> fejezet20_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));
Mw0 = 100.12;                                   % MMA moláris tömege [kg/kmol]
dHp = -57.8e3;                                  % polimerizációs hő [kJ/kmol]
y0 = [0.02; 4.0; 6.0; 0; 0; 0];                 % I, M, S (AIBN, MMA, etil-acetát) [kmol/m3], momentumok
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-14);

%% 20.1. példa – szakaszos reaktor 70 °C-on
% <<pelda1>>
k = pmma_kinetika(343.15);
fprintf('70 °C: kd = %.4f 1/h, kp = %.3e, ktd = %.3e m3/(kmol h)\n', k.d, k.p, k.td);
[t, Y] = ode45(@(t, y) pmma_rhs(t, y, k), linspace(0, 40, 4001), y0, opt);
X = 1 - Y(:, 2)/y0(2);
i99 = find(X >= 0.99, 1);
t99 = t(i99-1) + (0.99 - X(i99-1))/(X(i99) - X(i99-1))*(t(i99) - t(i99-1));
DPn = Y(:, 5)./Y(:, 4);  DPw = Y(:, 6)./Y(:, 5);
fprintf('99 %%-os konverzió: t = %.2f h\n', t99);
fprintf('ekkor: DPn = %.0f, DPw = %.0f, PDI = %.2f, Mn = %.0f, Mw = %.0f kg/kmol\n', ...
    interp1(t, DPn, t99), interp1(t, DPw, t99), interp1(t, DPw./DPn, t99), ...
    interp1(t, DPn, t99)*Mw0, interp1(t, DPw, t99)*Mw0);
[l0, l1, l2] = pmma_qssa(y0(1), y0(2), y0(3), k);
fprintf('kezdeti pillanatnyi DPn = l1/l0 = %.0f, élő gyökök: %.2e kmol/m3\n', l1/l0, l0);
q = -dHp*k.p*Y(:, 2).*arrayfun(@(i) pmma_qssa(Y(i, 1), Y(i, 2), Y(i, 3), k), (1:numel(t)).')/3600;
fprintf('hőfejlődés: kezdetben %.2f kW/m3, 5 h után %.2f kW/m3; összesen %.0f MJ/m3\n', ...
    q(1), interp1(t, q, 5), -dHp*y0(2)*0.99/1e3);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); plot(t, X, 'k', 'LineWidth', 1.6); grid on; xlabel('t [h]'); ylabel('X_M')
hold on; plot(t99, 0.99, 'ro'); title('konverzió')
subplot(1, 2, 2); plot(t(2:end), DPn(2:end), 'b', t(2:end), DPw(2:end), 'r--', 'LineWidth', 1.6); grid on
xlabel('t [h]'); ylabel('polimerizációs fok'); legend('DP_n', 'DP_w', 'Location', 'east'); title('kumulált átlagok')
abra_mentes(f1, 'ch20_szakaszos', [16 6.5]);

%% 20.2. példa – a hőmérséklet hatása
% <<pelda2>>
TC = [50 60 70];  t99T = zeros(size(TC));
for j = 1:numel(TC)
    kj = pmma_kinetika(TC(j) + 273.15);
    [tj, Yj] = ode45(@(t, y) pmma_rhs(t, y, kj), linspace(0, 400, 40001), y0, opt);
    Xj = 1 - Yj(:, 2)/y0(2);  i = find(Xj >= 0.99, 1);
    if isempty(i)
        fprintf('%d °C: 400 h alatt X = %.3f (iniciátor maradék %.1f %%)\n', TC(j), Xj(end), 100*Yj(end, 1)/y0(1));
        continue
    end
    t99T(j) = tj(i);
    fprintf('%d °C: t99 = %6.1f h, DPn = %5.0f, PDI = %.2f, maradék iniciátor %.1f %%\n', TC(j), tj(i), ...
        Yj(i, 5)/Yj(i, 4), Yj(i, 6)*Yj(i, 4)/Yj(i, 5)^2, 100*Yj(i, 1)/y0(1));
end
% <<pelda2_vege>>

%% 20.3. példa – folyamatos TKE ugyanakkora tartózkodási idővel
% <<pelda3>>
tau = t99;
[~, Yc] = ode45(@(t, y) pmma_rhs(t, y, k, y0, tau), [0 15*tau], y0, opt);
yc = Yc(end, :).';
fprintf('TKE, tau = %.2f h: X = %.3f, DPn = %.0f, PDI = %.2f, Mn = %.0f kg/kmol\n', tau, ...
    1 - yc(2)/y0(2), yc(5)/yc(4), yc(6)*yc(4)/yc(5)^2, yc(5)/yc(4)*Mw0);
taus = [1 2 5 10 20 50 100];  XT = zeros(size(taus));
for j = 1:numel(taus)
    [~, Yt] = ode45(@(t, y) pmma_rhs(t, y, k, y0, taus(j)), [0 15*taus(j)], y0, opt);
    XT(j) = 1 - Yt(end, 2)/y0(2);
end
fprintf('tau [h]: %s\nX:       %s\n', sprintf('%6g', taus), sprintf('%6.3f', XT));
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
semilogx(taus, XT, 'bo-', 'LineWidth', 1.5); hold on
semilogx(t(2:end), X(2:end), 'k--', 'LineWidth', 1.3); grid on
xlabel('\tau (TKE), illetve t (szakaszos) [h]'); ylabel('X_M'); xlim([0.5 100])
legend('folyamatos TKE', 'szakaszos', 'Location', 'southeast')
abra_mentes(f2, 'ch20_tke', [10 7]);

%% 20.4. példa – a kvázistacionárius közelítés ellenőrzése
% <<pelda4>>
z0 = [y0(1:3); 0; 0; 0; y0(4:6)];
try
    [tf, Z] = ode15s(@(t, z) pmma_teljes(t, z, k), [0 1e-3 0.01 0.1 1 5], z0, odeset('RelTol', 1e-8, 'AbsTol', 1e-16));
catch                                            % ha az ode15s nem érhető el (pl. Octave SUNDIALS nélkül)
    [tf, Z] = ode23s(@(t, z) pmma_teljes(t, z, k), [0 1e-3 0.01 0.1 1 5], z0, odeset('RelTol', 1e-6, 'AbsTol', 1e-16));
end
[tq, Yq] = ode45(@(t, y) pmma_rhs(t, y, k), [0 1e-3 0.01 0.1 1 5], y0, opt);
fprintf('teljes modell / QSSA:\n');
for i = 2:numel(tf)
    fprintf('t = %5.3f h: l0 %.3e / %.3e, X %.4f / %.4f, DPn %5.1f / %5.1f\n', tf(i), ...
        Z(i, 4), pmma_qssa(Z(i, 1), Z(i, 2), Z(i, 3), k), 1 - Z(i, 2)/y0(2), 1 - Yq(i, 2)/y0(2), ...
        (Z(i, 8) + Z(i, 5))/(Z(i, 7) + Z(i, 4)), Yq(i, 5)/Yq(i, 4));
end
% <<pelda4_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
fprintf('20.1: AIBN felezési ideje 70 °C-on: %.2f h; 60 °C-on: %.2f h\n', log(2)/k.d, log(2)/pmma_kinetika(333.15).d);
nu0 = k.p*y0(2)/sqrt(2*k.f*k.d*y0(1)*k.td);       % = kp M l0 / Ri
fprintf('20.2: kinetikus lánchossz (átadás nélkül) nu = %.0f; diszproporcionálódással DPn = nu\n', nu0);
CM = k.tm/k.p;  CS = k.ts/k.p;
fprintf('20.3: CM = %.2e, CS = %.2e, 1/DPn = 1/nu + CM + CS S/M = %.3e -> DPn = %.0f\n', CM, CS, ...
    1/nu0 + CM + CS*y0(3)/y0(2), 1/(1/nu0 + CM + CS*y0(3)/y0(2)));
fprintf('20.4: adiabatikus hőmérséklet-emelkedés teljes konverziónál: %.0f K (rho cp = 1800 kJ/(m3 K))\n', ...
    -dHp*y0(2)/1800);
y2 = y0;  y2(1) = 2*y0(1);
[t2, Y2] = ode45(@(t, y) pmma_rhs(t, y, k), linspace(0, 40, 4001), y2, opt);
X2 = 1 - Y2(:, 2)/y0(2);  i = find(X2 >= 0.99, 1);
fprintf('20.5: kétszeres iniciátor: t99 = %.2f h, DPn = %.0f (eredetileg %.2f h, %.0f)\n', t2(i), ...
    Y2(i, 5)/Y2(i, 4), t99, interp1(t, DPn, t99));
