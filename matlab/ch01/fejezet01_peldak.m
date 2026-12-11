%% 1. fejezet – Modellezési szemlélet és rendszermodellek
% A könyv 1.2–1.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch01 mappából:
%   >> fejezet01_peldak
% A szkript a könyv ábráit a konyv/abrak mappába menti.
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 1.2. példa – két sorba kötött tartály állapottér-modellje
% <<pelda2>>
p = struct('A1', 2, 'A2', 1, 'R1', 50, 'R2', 150);  % m2, m2, s/m2, s/m2
[A, B] = ket_tartaly(p);
fprintf('A = %s,  B = %s\n', mat2str(A, 4), mat2str(B', 4));
fprintf('sajátértékek [1/s]: %s\n', mat2str(eig(A)', 4));
Qc = [B, A*B];                                  % irányíthatósági mátrix
fprintf('rang [B AB] = %d\n', rank(Qc));
for C = {[0 1], [1 0]}                          % h2-t, ill. h1-et mérjük
    Qo = [C{1}; C{1}*A];                        % megfigyelhetőségi mátrix
    fprintf('C = %s:  rang [C; CA] = %d\n', mat2str(C{1}), rank(Qo));
end
% <<pelda2_vege>>

%% 1.3. példa – recirkulációs kör számítása szakítással
% <<pelda3>>
pr = struct('F0', 100, 'X', 0.25, 'r', 0.98);     % kmol/h, -, -
g  = @(R) recirkulacio(R, pr);
Rpontos = pr.r*(1 - pr.X)*pr.F0/(1 - pr.r*(1 - pr.X));   % zárt alak
[Rd, kd, hd] = direkt_iteracio(g, 0, 1e-6, 500);
[Rw, nw, hw] = wegstein(g, 0, 1e-6, 50);
fprintf('R (zárt alak) = %.4f kmol/h\n', Rpontos);
fprintf('direkt iteráció: R = %.4f, %d iteráció\n', Rd, kd);
fprintf('Wegstein:        R = %.4f, %d függvényhívás\n', Rw, nw);
be = pr.F0 + Rpontos;                             % a reaktorba lépő A
fprintf('reaktorba: %.2f, B termék: %.2f, A veszteség: %.2f kmol/h, teljes konverzió: %.4f\n', ...
    be, pr.X*be, (1 - pr.r)*(1 - pr.X)*be, pr.X*be/pr.F0);
% <<pelda3_vege>>

f2 = figure('Visible', 'off');
semilogy(0:numel(hd)-1, abs(hd - Rpontos), 'o-', 'MarkerSize', 3, 'LineWidth', 1.2); hold on
semilogy(0:numel(hw)-1, max(abs(hw - Rpontos), 1e-14), 's-', 'MarkerSize', 5, 'LineWidth', 1.2);
grid on; xlabel('iteráció'); ylabel('|R_k - R^*| [kmol/h]')
legend('direkt iteráció', 'Wegstein', 'Location', 'northeast')
abra_mentes(f2, 'ch01_recirkulacio', [15 7]);

%% 1.4. példa – merev modell megoldása: az oregonátor
% <<pelda4>>
y0 = [1; 2; 3];
tic; [t1, Y1] = ode45(@oregonator, [0 25], y0);  c1 = toc;
try
    tic; [t2, Y2] = ode15s(@oregonator, [0 25], y0); c2 = toc;
catch   % SUNDIALS nélkül fordított Octave-ban nincs ode15s: helyette ode23s
    tic; [t2, Y2] = ode23s(@oregonator, [0 25], y0); c2 = toc;
end
fprintf('[0, 25]:  ode45 %d lépés (%.2f s),  ode15s %d lépés (%.2f s)\n', ...
    numel(t1) - 1, c1, numel(t2) - 1, c2);
fprintf('y(25): ode45 %s, ode15s %s\n', mat2str(Y1(end,:), 5), mat2str(Y2(end,:), 5));
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-6);
[t, Y] = ode23s(@oregonator, [0 1000], y0, opts);
csucs = find(Y(2:end-1,1) > Y(1:end-2,1) & Y(2:end-1,1) >= Y(3:end,1) & Y(2:end-1,1) > 1e4) + 1;
fprintf('y1 csúcsai: t = %s\n', mat2str(t(csucs)', 5));
fprintf('periódus: %s,  max y1 = %.4g\n', mat2str(diff(t(csucs))', 5), max(Y(:,1)));
% <<pelda4_vege>>

f3 = figure('Visible', 'off');
semilogy(t, Y, 'LineWidth', 1.2); grid on; xlim([0 1000])
xlabel('t (dimenziótlan)'); ylabel('y_i'); legend('y_1', 'y_2', 'y_3', 'Location', 'southeast')
abra_mentes(f3, 'ch01_oregonator', [15 7.5]);

%% A feladatok ellenőrző számításai
% 1.2. feladat – a két tartály ugrásválasza
q = 0.01;                                         % m3/s
hss = -A\B*q;
fprintf('\n1.2: stacionárius szintek: h1 = %.3f m, h2 = %.3f m\n', hss);
[tt, H] = ode45(@(t,h) A*h + B*q, [0 2000], [0; 0], odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
t95 = @(i) fzero(@(x) interp1(tt, H(:,i), x, 'pchip') - 0.95*hss(i), [10 1900]);
fprintf('1.2: 95%%-os szint: h1-nél t = %.1f s, h2-nél t = %.1f s\n', t95(1), t95(2));
f1 = figure('Visible', 'off');
plot(tt, H, 'LineWidth', 1.6); grid on; xlabel('t [s]'); ylabel('h [m]')
legend('h_1', 'h_2', 'Location', 'southeast')
abra_mentes(f1, 'ch01_tartalyok', [15 7]);

% 1.3. feladat – recirkuláció 95%-os visszanyeréssel
pr2 = pr;  pr2.r = 0.95;  g2 = @(R) recirkulacio(R, pr2);
[Rd2, kd2] = direkt_iteracio(g2, 0, 1e-6, 500);
[Rw2, nw2] = wegstein(g2, 0, 1e-6, 50);
be2 = pr2.F0 + Rd2;
fprintf('1.3: R = %.4f kmol/h (direkt: %d iteráció, Wegstein: %d hívás), teljes konverzió: %.4f\n', ...
    Rd2, kd2, nw2, pr2.X*be2/pr2.F0);

% 1.5. feladat – másodrendű bemenet–kimenet modell állapottér-alakja
z = 0.3;  w0 = 0.5;  K = 2;
A5 = [0 1; -w0^2 -2*z*w0];  B5 = [0; K*w0^2];
fprintf('1.5: sajátértékek: %s\n', mat2str(eig(A5).', 4));
[t5, X5] = ode45(@(t,x) A5*x + B5, 0:0.001:60, [0; 0], odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
[ym, im] = max(X5(:,1));
fprintf('1.5: csúcs: t = %.3f s, y = %.4f, túllendülés = %.1f %%, y(60) = %.4f\n', ...
    t5(im), ym, (ym - K)/K*100, X5(end,1));
