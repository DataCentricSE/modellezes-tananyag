%% II. kötet, 1. fejezet – MI a modellezésben: surrogate modellek és kísérlettervezés
% Futtatás a matlab/k2/ch01 mappából:  >> fejezet01_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'));  addpath(fullfile('..', '..', 'ch21'));  addpath(fullfile('..', '..', 'ch09'));

%% 1.1. példa – surrogate modell a metanolreaktorhoz
% <<pelda1>>
H = halton(30, [2 3]);                          % tértöltő (kvázi-véletlen) kísérleti terv [0,1]^2-ben
Tt = 220 + 60*H(:, 1);  Pt = 50 + 100*H(:, 2);
St = metanol_S(Tt, Pt);                         % 30 „drága” szimuláció
[Tg, Pg] = meshgrid(220:10:280, 50:20:150);     % validációs rács (42 pont)
Sg = metanol_S(Tg(:), Pg(:));
skal = @(T, P) [(T - 220)/60, (P - 50)/100];
kv = @(U) [ones(size(U, 1), 1) U U.^2 U(:, 1).*U(:, 2)];   % másodfokú válaszfelület
b = kv(skal(Tt, Pt))\St;
[w, ep, loo] = rbf_illeszt(skal(Tt, Pt), St, [1 2 3 4 6 8]);
Sq = kv(skal(Tg(:), Pg(:)))*b;  Sr = rbf_ertek(skal(Tg(:), Pg(:)), skal(Tt, Pt), w, ep);
fprintf('tanító pontok: %d, validációs pontok: %d, S tartománya: %.2f ... %.2f\n', 30, 42, min(Sg), max(Sg));
fprintf('másodfokú felület:  RMSE = %.3f, max. hiba = %.3f\n', sqrt(mean((Sq - Sg).^2)), max(abs(Sq - Sg)));
fprintf('RBF (eps = %g):      RMSE = %.3f, max. hiba = %.3f\n', ep, sqrt(mean((Sr - Sg).^2)), max(abs(Sr - Sg)));
fprintf('   LOO-RMSE az eps = 1, 2, 3, 4, 6, 8 értékekre: %s\n', sprintf('%.2f ', loo));
[Tf, Pf] = meshgrid(linspace(220, 280, 121), linspace(50, 150, 101));
Sf = rbf_ertek(skal(Tf(:), Pf(:)), skal(Tt, Pt), w, ep);  [Smax, im] = max(Sf);
fprintf('RBF-optimum: T = %.1f °C, P = %.0f bar, S_surr = %.2f, S_valódi = %.2f\n', Tf(im), Pf(im), Smax, ...
    metanol_S(Tf(im), Pf(im)));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
contourf(Tf, Pf, reshape(Sf, size(Tf)), 15); colorbar; hold on
plot(Tt, Pt, 'wo', 'MarkerFaceColor', 'k'); plot(Tf(im), Pf(im), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r')
xlabel('T [°C]'); ylabel('P [bar]'); title('RBF surrogate: S(T, P)')
abra_mentes(f1, 'k2_ch01_surrogate', [11 8]);

%% 1.2. példa – a surrogate szekvenciális finomítása az optimum közelében
% <<pelda2>>
Ti = Tt;  Pi = Pt;  Si = St;  naplo = zeros(0, 4);
fprintf('%-6s %8s %8s %8s %9s %9s\n', 'lépés', 'T [°C]', 'P [bar]', 'S_surr', 'S_valódi', 'eddigi max');
for it = 1:10
    [wi, epi] = rbf_illeszt(skal(Ti, Pi), Si, [1 2 3 4 6 8]);            % surrogate az eddigi pontokra
    Sfi = rbf_ertek(skal(Tf(:), Pf(:)), skal(Ti, Pi), wi, epi);  [Sm, ii] = max(Sfi);
    if min(sum((skal(Ti, Pi) - skal(Tf(ii), Pf(ii))).^2, 2)) < 1e-8, break; end   % az optimum már mért pont: kész
    Sv = metanol_S(Tf(ii), Pf(ii));                                      % egy új „drága” szimuláció az optimumjelöltben
    Ti(end + 1) = Tf(ii);  Pi(end + 1) = Pf(ii);  Si(end + 1) = Sv;  naplo(end + 1, :) = [Tf(ii) Pf(ii) Sm Sv]; %#ok<SAGROW>
    fprintf('%-6d %8.1f %8.0f %8.3f %9.3f %9.3f\n', it, Tf(ii), Pf(ii), Sm, Sv, max(Si));
end
[Sb, ib] = max(Si);  Te = (254:0.5:261).';  Se = metanol_S(Te, 150*ones(size(Te)));  [Sx, ix] = max(Se);
fprintf('%d szimuláció után a legjobb pont: T = %.1f °C, P = %.0f bar, S = %.3f\n', numel(Si), Ti(ib), Pi(ib), Sb);
fprintf('ellenőrzés a valódi modellel (P = 150 bar, T = 254...261 °C, 0,5 °C lépés): maximum %.3f, T = %.1f °C\n', Sx, Te(ix));
% <<pelda2_vege>>
f1b = figure('Visible', 'off');
subplot(1, 2, 1); contourf(Tf, Pf, reshape(Sfi, size(Tf)), 15); hold on
plot(Tt, Pt, 'wo', 'MarkerFaceColor', 'k', 'MarkerSize', 4); plot(naplo(:, 1), naplo(:, 2), 'r.-', 'MarkerSize', 14)
plot(Ti(ib), Pi(ib), 'rp', 'MarkerSize', 13, 'MarkerFaceColor', 'r'); xlabel('T [°C]'); ylabel('P [bar]'); title('finomított surrogate')
xlim([240 270]); ylim([120 150])
subplot(1, 2, 2); k = (1:size(naplo, 1)).';  plot(k, naplo(:, 3), 'b-o', k, naplo(:, 4), 'r-s', 'LineWidth', 1.2); grid on
xlabel('finomító lépés'); ylabel('S az optimumjelöltben'); legend('surrogate', 'valódi modell', 'Location', 'southeast')
abra_mentes(f1b, 'k2_ch01_finomitas', [16 6.5]);

%% 1.3. példa – Fisher-információ és optimális kísérlettervezés (kemosztát)
% <<pelda3>>
th = [0.5 0.2];                                  % mu_max [1/h], Ks [g/l]
Sf_ = @(D) th(2)*D./(th(1) - D);
gr = @(D) [-th(2)*D./(th(1) - D).^2, D./(th(1) - D)];     % dS/dmu_max, dS/dKs
sig = @(D) sqrt(0.01^2 + (0.05*Sf_(D)).^2);              % mérési hiba: 0,01 g/l + 5 % relatív
F = @(D) gr(D).'*diag(1./sig(D).^2)*gr(D);                % Fisher-információs mátrix
terv = {(0.05:0.05:0.40).', 'egyenletes, 8 pont';  [0.05 0.05 0.05 0.05 0.45 0.45 0.45 0.45].', 'szélső 2 x 4 pont'};
Dl = 0.05:0.01:0.45;  best = -Inf;               % D-optimális kétpontos terv kereséssel
for a = Dl, for c = Dl, if c > a
    d = det(F([a a a a c c c c].'));  if d > best, best = d; Dopt = [a c]; end
end, end, end
terv(3, :) = {[repmat(Dopt(1), 4, 1); repmat(Dopt(2), 4, 1)], sprintf('D-opt. %.2f/%.2f', Dopt)};
fprintf('%-20s %10s %10s %10s %9s %9s %7s\n', 'terv', 'det(F)', 'tr(V)', 'max eig V', 'sd(mu)', 'sd(Ks)', 'rho');
for i = 1:3
    V = inv(F(terv{i, 1}));  sd = sqrt(diag(V)).';
    fprintf('%-20s %10.3e %10.3e %10.3e %9.4f %9.4f %7.3f\n', terv{i, 2}, det(F(terv{i, 1})), trace(V), ...
        max(eig(V)), sd, V(1, 2)/prod(sd));
end
% <<pelda3_vege>>
f2 = figure('Visible', 'off');  fi = linspace(0, 2*pi, 200);  szin = {'b-', 'g-', 'r-'};  hold on   % 95 %-os konfidenciaellipszisek
for i = 1:3
    V = inv(F(terv{i, 1}));  Lc = chol(V, 'lower');  E = sqrt(5.991)*Lc*[cos(fi); sin(fi)];
    plot(th(1) + E(1, :), th(2) + E(2, :), szin{i}, 'LineWidth', 1.3);
end
plot(th(1), th(2), 'k+', 'MarkerSize', 10); grid on; xlabel('\mu_{max} [1/h]'); ylabel('K_S [g/l]')
legend(terv{:, 2}, 'Location', 'northwest'); title('a paraméterbecslés 95 %-os konfidenciatartománya')
abra_mentes(f2, 'k2_ch01_doe', [11 7.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
H15 = halton(15, [2 3]);  T15 = 220 + 60*H15(:, 1);  P15 = 50 + 100*H15(:, 2);  S15 = St(1:15);
[w15, ep15] = rbf_illeszt(skal(T15, P15), S15, [1 2 3 4 6 8]);
fprintf('1.1: 15 pont: RBF RMSE = %.3f (eps = %g); másodfokú RMSE = %.3f\n', ...
    sqrt(mean((rbf_ertek(skal(Tg(:), Pg(:)), skal(T15, P15), w15, ep15) - Sg).^2)), ep15, ...
    sqrt(mean((kv(skal(Tg(:), Pg(:)))*(kv(skal(T15, P15))\S15) - Sg).^2)));
k3 = @(U) [kv(U) U.^3 U(:, 1).^2.*U(:, 2) U(:, 1).*U(:, 2).^2];
U = skal(Tt, Pt);  e2 = 0;  e3 = 0;
for i = 1:30
    m = true(30, 1);  m(i) = false;
    e2 = e2 + (kv(U(i, :))*(kv(U(m, :))\St(m)) - St(i))^2;
    e3 = e3 + (k3(U(i, :))*(k3(U(m, :))\St(m)) - St(i))^2;
end
fprintf('1.2: LOO-RMSE: másodfokú %.3f, harmadfokú %.3f\n', sqrt(e2/30), sqrt(e3/30));
Dmag = [0.40 0.42 0.44 0.46 0.40 0.42 0.44 0.46].';  V = inv(F(Dmag));
fprintf('1.3: csak nagy D (0.40-0.46): rho = %.3f, sd = %.4f / %.4f\n', V(1, 2)/sqrt(V(1, 1)*V(2, 2)), sqrt(diag(V)));
Sqf = kv(skal(Tf(:), Pf(:)))*b;  [~, iq] = max(Sqf);  Sv = metanol_S(Tf(iq), Pf(iq));
fprintf('1.4: másodfokú optimum: T = %.1f °C, P = %.0f bar, S_surr = %.2f, S_valódi = %.2f\n', Tf(iq), Pf(iq), Sqf(iq), Sv);
fprintf('1.5: Halton-pontok minimális távolsága (skálázott): %.3f; 30 pont rácsban (6x5): %.3f\n', ...
    min(pdist_(H)), min(pdist_([kron((0:5).'/5, ones(5, 1)) repmat((0:4).'/4, 6, 1)])));
