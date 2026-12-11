%% 3. fejezet – Részletes és redukált modellek
% A könyv 3.1–3.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch03 mappából:
%   >> fejezet03_peldak
% A szkript a könyv ábráit a konyv/abrak mappába menti.
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

% <<beallitas>>
opts  = odeset('RelTol', 1e-10, 'AbsTol', 1e-13);  % pontos megoldás (nem merev eset)
opts2 = odeset('RelTol', 1e-8,  'AbsTol', 1e-11);  % merev esetekhez (ode23s)
c0 = [1; 0; 0];                                    % kezdeti koncentrációk [mol/l]
% <<beallitas_vege>>

%% 3.1. példa – a részletes modell (M)
% <<pelda1>>
k = [0.01 0.01 0.02];                % sebességi állandók [1/s]
t = (0:1:500)';                      % kiértékelési időpontok [s]
[t, C] = ode45(@(t,c) merleg_reszletes(t,c,k), t, c0, opts);

A = rendszermatrix(k);               % dc/dt = A*c
lambda = sort(eig(A(1:2,1:2)));      % a B-C alrendszer sajátértékei
fprintf('sajátértékek [1/s]: %s\n', mat2str(lambda', 4));
for ti = [50 100 200 500]
    fprintf('t = %4d s   c = %s\n', ti, mat2str((expm(A*ti)*c0)', 4));
end
% <<pelda1_vege>>
fprintf('max. eltérés ode45 – expm (t = 100 s): %.1e mol/l\n', ...
    max(abs(C(t == 100, :)' - expm(A*100)*c0)));

r = [k(1)*C(:,1), k(2)*C(:,2), k(3)*C(:,1)];          % reakciósebességek
R = zeros(size(C));                                     % komponensforrások
for i = 1:numel(t), R(i,:) = merleg_reszletes(0, C(i,:)', k)'; end
f1 = figure('Visible', 'off');
subplot(3,1,1); plot(t, C, 'LineWidth', 1.4); grid on
ylabel('c [mol/l]'); legend('c_B', 'c_C', 'c_D', 'Location', 'east')
subplot(3,1,2); plot(t, r, 'LineWidth', 1.4); grid on
ylabel('r [mol/(l s)]'); legend('r_1', 'r_2', 'r_3', 'Location', 'east')
subplot(3,1,3); plot(t, R, 'LineWidth', 1.4); grid on
ylabel('R [mol/(l s)]'); xlabel('t [s]'); legend('R_B', 'R_C', 'R_D', 'Location', 'east')
abra_mentes(f1, 'ch03_alapeset', [15 15]);

%% 3.2. példa – explicit Euler-módszer merev rendszeren
% <<pelda2>>
km = [1 1 0.01];                                 % merev eset [1/s]
lam = eig(rendszermatrix(km));
lam = lam(abs(lam) > 1e-12);                     % a cD-hez tartozó 0 sajátérték nélkül
dtmax = 2/max(abs(lam));                         % stabilitási határ
fprintf('merevségi arány: %.1f   dt_max = %.4f s\n', max(abs(lam))/min(abs(lam)), dtmax);
for dt = [0.5 0.9 1.0 1.1]
    [~, Ce] = explicit_euler(@merleg_reszletes, 20, c0, dt, km);
    fprintf('dt = %3.1f s   c(20 s) = %s\n', dt, mat2str(Ce(end,:), 4));
end
fprintf('pontos:         c(20 s) = %s\n', mat2str((expm(rendszermatrix(km)*20)*c0)', 4));
% <<pelda2_vege>>

tp = linspace(0, 20, 400);
cp = zeros(size(tp));
for i = 1:numel(tp), x = expm(rendszermatrix(km)*tp(i))*c0; cp(i) = x(2); end
f2 = figure('Visible', 'off');
plot(tp, cp, 'k', 'LineWidth', 2); hold on
jel = {'o-', 's-', '^-'}; dts = [0.5 0.9 1.1];
for j = 1:3
    [te, Ce] = explicit_euler(@merleg_reszletes, 20, c0, dts(j), km);
    plot(te, Ce(:,2), jel{j}, 'MarkerSize', 3);
end
ylim([-1 1.5]); grid on; xlabel('t [s]'); ylabel('c_C [mol/l]')
legend('pontos', 'Euler, \Delta t = 0,5 s', 'Euler, \Delta t = 0,9 s', ...
       'Euler, \Delta t = 1,1 s', 'Location', 'northwest')
abra_mentes(f2, 'ch03_euler', [15 7.5]);

%% 3.3. példa – gyors (RM1) és lassú (RM2) redukált modell
% <<pelda3>>
kr = [0.04 0.05 0.0005];                         % k1 ~ k2 >> k3 [1/s]
keff = kr(3)*kr(2)/(kr(1) + kr(2));              % látszólagos sebességi állandó
fprintf('eps = %.4f   K = %.2f   keff = %.4e 1/s   t_1/2 = %.0f s\n', ...
    kr(3)/kr(1), kr(1)/kr(2), keff, log(2)/keff);
Ar = rendszermatrix(kr);
fprintf('sajátértékek [1/s]: %s\n', mat2str(sort(eig(Ar(1:2,1:2)))', 4));
for ti = [10 50 1000 2000]
    fprintf('t = %4d s  M: %s  RM1: %s  RM2: %s\n', ti, ...
        mat2str((expm(Ar*ti)*c0)', 4), mat2str(rm1_gyors(ti, kr)', 4), ...
        mat2str(rm2_lassu(ti, kr)', 4));
end
% <<pelda3_vege>>

tl = logspace(-1, log10(2e4), 400);
M = zeros(3, numel(tl));
for i = 1:numel(tl), M(:,i) = expm(Ar*tl(i))*c0; end
R1 = rm1_gyors(tl, kr);  R2 = rm2_lassu(tl, kr);
f3 = figure('Visible', 'off');
nev = {'c_B', '', 'c_D'};
for j = [1 3]
    subplot(1, 2, (j+1)/2)
    semilogx(tl, M(j,:), 'k', 'LineWidth', 2); hold on
    semilogx(tl, R1(j,:), '--', 'LineWidth', 1.4);
    semilogx(tl, R2(j,:), ':', 'LineWidth', 2);
    grid on; xlabel('t [s]'); title(nev{j}); ylim([0 1])
end
subplot(1,2,1); ylabel('c [mol/l]')
subplot(1,2,2); legend('részletes (M)', 'gyors (RM1)', 'lassú (RM2)', 'Location', 'northwest')
abra_mentes(f3, 'ch03_redukalt', [16 7.5]);

%% 3.4. példa – enzimkatalizált reakció, Michaelis–Menten-közelítés
% <<pelda4>>
pA = struct('k1', 100, 'k2', 20, 'k3', 10, 'cE0', 0.02, 'cS0', 1);  % A eset
pB = struct('k1',  10, 'k2', 80, 'k3', 10, 'cE0', 0.02, 'cS0', 1);  % B eset
for p = [pA pB]
    KM   = (p.k2 + p.k3)/p.k1;                   % Michaelis-állandó [mol/l]
    vmax = p.k3*p.cE0;                           % határsebesség [mol/(l s)]
    tgy  = 1/(p.k1*p.cS0 + p.k2 + p.k3);         % gyors időállandó [s]
    epsSS = p.cE0/(p.cS0 + KM);                  % Segel–Slemrod-mérőszám
    fprintf('KM = %.3g mol/l  vmax = %.3g mol/(l s)  tau_gy = %.3g s  eps_SS = %.3g\n', ...
        KM, vmax, tgy, epsSS);
    [te, Y] = ode23s(@(t,y) enzim_reszletes(t,y,p), [0 20], [p.cS0; 0], opts2);
    fprintf('   cS(10 s) = %.4f   cS(20 s) = %.4f mol/l\n', ...
        interp1(te, Y(:,1), 10), Y(end,1));
end
% <<pelda4_vege>>

f4 = figure('Visible', 'off');
for p = [pA pB]
    [te, Y] = ode23s(@(t,y) enzim_reszletes(t,y,p), [0 20], [p.cS0; 0], opts2);
    [tm, S] = ode23s(@(t,y) michaelis_menten(t,y,p), [0 20], p.cS0, opts2);
    KM = (p.k2 + p.k3)/p.k1;
    subplot(2,1,1); plot(te, Y(:,1), 'LineWidth', 1.8); hold on
    plot(tm, S, 'k:', 'LineWidth', 1.5)
    subplot(2,1,2); plot(te, Y(:,2), 'LineWidth', 1.8); hold on
    plot(tm, p.cE0*S./(KM + S), 'k:', 'LineWidth', 1.5)
end
subplot(2,1,1); grid on; ylabel('c_S [mol/l]')
legend('A: részletes', 'A: Michaelis–Menten', 'B: részletes', 'B: Michaelis–Menten')
subplot(2,1,2); grid on; ylabel('c_{ES} [mol/l]'); xlabel('t [s]')
abra_mentes(f4, 'ch03_enzim', [15 11]);

%% A feladatok ellenőrző számításai
% 3.1. feladat
c100 = expm(rendszermatrix(k)*100)*c0;
fprintf('\n3.1: c(100 s) = %s, összeg = %.4f\n', mat2str(c100', 4), sum(c100));
% 3.2. feladat
fprintf('3.2: dt_max = %.4f s, RM2: dt_max = %.0f s\n', dtmax, 2/(km(2)*km(3)/(km(1)+km(2))));
% 3.3. feladat
cM = expm(Ar*1000)*c0;  cR = rm2_lassu(1000, kr);
fprintf('3.3: cD_M = %.4f, cD_RM2 = %.4f, rel. hiba = %.2f %%\n', ...
    cM(3), cR(3), (cR(3) - cM(3))/cM(3)*100);
% 3.4. feladat
KM = (pA.k2 + pA.k3)/pA.k1;  vmax = pA.k3*pA.cE0;  X = 0.9;
t90mm = (KM*log(1/(1-X)) + pA.cS0*X)/vmax;
[te, Y] = ode23s(@(t,y) enzim_reszletes(t,y,pA), [0 20], [pA.cS0; 0], opts2);
t90M = fzero(@(x) interp1(te, Y(:,1), x, 'pchip') - (1-X)*pA.cS0, [0.1 20]);
fprintf('3.4: t90 (MM, zárt alak) = %.3f s,  t90 (részletes) = %.3f s\n', t90mm, t90M);
% 3.5. feladat
for cE0 = [0.02 0.5]
    p = pA;  p.cE0 = cE0;
    vmax = p.k3*cE0;  t50 = (KM*log(2) + 0.5*p.cS0)/vmax;
    [~, Y] = ode23s(@(t,y) enzim_reszletes(t,y,p), [0 t50], [p.cS0; 0], opts2);
    fprintf(['3.5: cE0 = %.2f: eps_SS = %.4f, t50_MM = %.4f s, részletes: ' ...
             'cS = %.4f, cES = %.4f, cP = %.4f\n'], cE0, cE0/(p.cS0 + KM), t50, ...
             Y(end,1), Y(end,2), p.cS0 - Y(end,1) - Y(end,2));
end
