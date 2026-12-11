%% 3. fejezet – Részletes és redukált modellek (MATLAB/Octave)
% A könyv 3.1–3.4. példáinak és a feladatok ellenőrző számításainak
% MATLAB-változata. Az eredmények egyeznek a python/03_redukalt_modellek.ipynb
% notebook kimenetével.
clear; close all; clc
opts  = odeset('RelTol', 1e-10, 'AbsTol', 1e-13);   % nem merev feladatokhoz
opts2 = odeset('RelTol', 1e-8,  'AbsTol', 1e-11);   % merev feladatokhoz (ode23s)
c0 = [1; 0; 0];                                   % mol/l

%% 3.1. példa – részletes modell (M)
k = [0.01 0.01 0.02];                             % 1/s (a diasor alapesete)
[t, C] = ode45(@(t,c) merleg_reszletes(t,c,k), 0:1:500, c0, opts);
A = rendszermatrix(k);
fprintf('sajátértékek [1/s]: %s\n', mat2str(sort(eig(A(1:2,1:2)))', 4));
for ti = [50 100 200 500]
    fprintf('t = %4d s  c = %s\n', ti, mat2str((expm(A*ti)*c0)', 4));
end
figure(1)
subplot(3,1,1); plot(t, C); ylabel('c [mol/l]'); legend('c_B','c_C','c_D'); grid on
subplot(3,1,2); plot(t, [k(1)*C(:,1) k(2)*C(:,2) k(3)*C(:,1)]);
ylabel('r [mol/(l s)]'); legend('r_1','r_2','r_3'); grid on
R = zeros(size(C));
for i = 1:numel(t), R(i,:) = merleg_reszletes(0, C(i,:)', k)'; end
subplot(3,1,3); plot(t, R); ylabel('R [mol/(l s)]'); xlabel('idő [s]');
legend('R_B','R_C','R_D'); grid on

%% 3.2. példa – explicit Euler merev rendszeren
km = [1 1 0.01];
lam = eig(rendszermatrix(km)); lam = lam(abs(lam) > 0);
dtmax = 2/max(abs(lam));
fprintf('\nmerevségi arány: %.1f   dt_max = %.4f s\n', max(abs(lam))/min(abs(lam)), dtmax);
for dt = [0.5 0.9 1.0 1.1]
    [~, Ce] = explicit_euler(@merleg_reszletes, 20, c0, dt, km);
    fprintf('dt = %3.1f s  c(20 s) = %s\n', dt, mat2str(Ce(end,:), 4));
end
fprintf('pontos:          c(20 s) = %s\n', mat2str((expm(rendszermatrix(km)*20)*c0)', 4));

%% 3.3. példa – gyors (RM1) és lassú (RM2) redukált modell
kr = [0.04 0.05 0.0005];
keff = kr(3)*kr(2)/(kr(1)+kr(2));
fprintf('\nkeff = %.4e 1/s   felezési idő = %.1f s\n', keff, log(2)/keff);
Ar = rendszermatrix(kr);
for ti = [10 50 1000 2000]
    fprintf('t = %5d s  M: %s  RM1: %s  RM2: %s\n', ti, mat2str((expm(Ar*ti)*c0)', 4), ...
        mat2str(rm1_gyors(ti, kr)', 4), mat2str(rm2_lassu(ti, kr)', 4));
end
tl = logspace(-1, log10(2e4), 400);
M = zeros(3, numel(tl));
for i = 1:numel(tl), M(:,i) = expm(Ar*tl(i))*c0; end
R1 = rm1_gyors(tl, kr); R2 = rm2_lassu(tl, kr);
figure(2)
subplot(1,2,1); semilogx(tl, M(1,:), 'k', tl, R1(1,:), '--', tl, R2(1,:), ':'); title('c_B'); grid on
subplot(1,2,2); semilogx(tl, M(3,:), 'k', tl, R1(3,:), '--', tl, R2(3,:), ':'); title('c_D'); grid on
legend('részletes (M)', 'gyors (RM1)', 'lassú (RM2)')

%% 3.4. példa – enzimkinetika, Michaelis–Menten-közelítés
pA = struct('k1',100,'k2',20,'k3',10,'cE0',0.02,'cS0',1);
pB = struct('k1',10,'k2',80,'k3',10,'cE0',0.02,'cS0',1);
for p = [pA pB]
    KM = (p.k2 + p.k3)/p.k1;  vmax = p.k3*p.cE0;
    fprintf('\nKM = %.3g mol/l, vmax = %.3g mol/(l s), tau_gyors = %.3g s, cE0/(cS0+KM) = %.3g', ...
        KM, vmax, 1/(p.k1*p.cS0 + p.k2 + p.k3), p.cE0/(p.cS0 + KM));
end
fprintf('\n');
figure(3)
for p = [pA pB]
    [te, Y] = ode23s(@(t,y) enzim_reszletes(t,y,p), [0 20], [p.cS0; 0], opts2);
    [tm, S] = ode23s(@(t,y) michaelis_menten(t,y,p), [0 20], p.cS0, opts2);
    KM = (p.k2 + p.k3)/p.k1;
    subplot(2,1,1); plot(te, Y(:,1), tm, S, 'k:'); hold on; ylabel('c_S [mol/l]'); grid on
    subplot(2,1,2); plot(te, Y(:,2), tm, p.cE0*S./(KM + S), 'k:'); hold on
    ylabel('c_{ES} [mol/l]'); xlabel('idő [s]'); grid on
end

%% A feladatok ellenőrző számításai
c100 = expm(rendszermatrix(k)*100)*c0;
fprintf('\n3.1: c(100 s) = %s, összeg = %.4f\n', mat2str(c100', 4), sum(c100));
fprintf('3.2: dt_max = %.4f s\n', dtmax);
cM = expm(Ar*1000)*c0;  cR = rm2_lassu(1000, kr);
fprintf('3.3: cD_M = %.4f, cD_RM2 = %.4f, rel. hiba = %.2f %%\n', cM(3), cR(3), (cR(3)-cM(3))/cM(3)*100);
KM = (pA.k2 + pA.k3)/pA.k1;  vmax = pA.k3*pA.cE0;  X = 0.9;
t90mm = (KM*log(1/(1-X)) + pA.cS0*X)/vmax;
[te, Y] = ode23s(@(t,y) enzim_reszletes(t,y,pA), [0 20], [pA.cS0; 0], opts2);
t90M = fzero(@(x) interp1(te, Y(:,1), x, 'pchip') - (1-X)*pA.cS0, [0.1 20]);
fprintf('3.4: t90 (MM, zárt alak) = %.3f s,  t90 (részletes) = %.3f s\n', t90mm, t90M);
for cE0 = [0.02 0.5]
    p = pA; p.cE0 = cE0;
    vmax = p.k3*cE0;  t50 = (KM*log(2) + 0.5*p.cS0)/vmax;
    [~, Y] = ode23s(@(t,y) enzim_reszletes(t,y,p), [0 t50], [p.cS0; 0], opts2);
    fprintf('3.5: cE0 = %.2f: cE0/(cS0+KM) = %.4f, t50_MM = %.4f s, részletes: cS = %.4f, cES = %.4f, cP = %.4f\n', ...
        cE0, cE0/(p.cS0+KM), t50, Y(end,1), Y(end,2), p.cS0 - Y(end,1) - Y(end,2));
end
