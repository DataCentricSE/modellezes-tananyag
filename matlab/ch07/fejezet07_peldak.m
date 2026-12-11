%% 7. fejezet – Tartózkodásiidő-eloszlás és áramlási modellek
% A könyv 7.1–7.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch07 mappából:
%   >> fejezet07_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);

%% 7.1. példa – a TKE és a háromelemű kaszkád tartózkodásiidő-függvényei
% <<pelda1>>
tau = 3;  t = linspace(0, 60, 6001).';             % h (a farok miatt 20*tau-ig)
for N = [1 3]
    E = kaszkad_E(t, N, tau);
    R = rtd_fuggvenyek(t, E);
    fprintf('N = %d: terület = %.4f, t_átl = %.4f h, szórásnégyzet = %.4f h^2 (tau^2/N = %.4f)\n', ...
        N, R.A, R.tm, R.s2, tau^2/N);
    RR{N} = R;                                     %#ok<SAGROW>
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
for N = [1 3]
    R = RR{N};  subplot(1, 2, 1 + (N == 3));
    plot(t, R.E, t, R.F, t, R.I, t, R.Lambda, 'LineWidth', 1.5); grid on
    xlim([0 12]); ylim([0 1.05]); xlabel('t [h]'); title(sprintf('%d tartály, \\tau = 3 h', N))
    legend('E(t)', 'F(t)', 'I(t)', '\Lambda(t)', 'Location', 'east')
end
abra_mentes(f1, 'ch07_rtd', [16 7]);

%% 7.2. példa – kételemű kaszkád visszakeveredéssel
% <<pelda2>>
p = struct('B', 1, 'V1', 1, 'V2', 1, 'alfa', 0, 'cbe', 0);   % m3/h, m3, -, kmol/m3
tt = 0:0.01:40;  f2 = figure('Visible', 'off');  hold on
for alfa = [0 1 2 10]
    p.alfa = alfa;
    [~, c] = ode45(@(t,c) kaszkad_visszakeveredes(t, c, p), tt, [1; 0], opts);  % q = 1 kmol az 1. tartályba
    R = rtd_fuggvenyek(tt, c(:,2));
    [cmax, k] = max(c(:,2));
    fprintf('alfa = %4.1f: c2max = %.4f (t = %.2f h), t_átl = %.3f h, s2 = %.3f h^2, N_ekv = %.2f\n', ...
        alfa, cmax, tt(k), R.tm, R.s2, R.tm^2/R.s2);
    plot(tt, c(:,2), 'LineWidth', 1.5)
end
% <<pelda2_vege>>
grid on; box on; xlim([0 10]); xlabel('t [h]'); ylabel('c_2 [kmol/m^3]')
legend('\alpha = 0', '\alpha = 1', '\alpha = 2', '\alpha = 10')
abra_mentes(f2, 'ch07_visszakeveredes', [10 7]);

%% 7.3. példa – áramlási modell azonosítása impulzusválaszból
% <<pelda3>>
tm_ = [0 0.5 1 1.5 2 2.5 3 3.5 4 5 6 7 8 10 12].';                    % h
cm_ = [0 0.32 0.92 1.2 1.42 1.3 1.15 0.9 0.75 0.4 0.25 0.09 0.05 0.01 0].';  % kmol/m3
R = rtd_fuggvenyek(tm_, cm_);
fprintf('terület = %.4f kmol h/m3, t_átl = %.4f h, s2 = %.4f h^2, N = t_átl^2/s2 = %.3f\n', ...
    R.A, R.tm, R.s2, R.tm^2/R.s2);
for N = 2:4                                        % egész N, tau illesztése
    J = @(tau) sum((R.A*kaszkad_E(tm_, N, tau) - cm_).^2);
    [tauN, JN] = fminbnd(J, 1, 6);
    fprintf('N = %d: tau = %.4f h, négyzetes hibaösszeg = %.4f\n', N, tauN, JN);
end
J = @(x) sum((R.A*kaszkad_E(tm_, x(1), x(2)) - cm_).^2);
x = fminsearch(J, [3 3], optimset('TolX', 1e-8, 'TolFun', 1e-10));
fprintf('folytonos N: N = %.3f, tau = %.4f h, négyzetes hibaösszeg = %.4f\n', x(1), x(2), J(x));
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
subplot(1,2,1); tf = linspace(0, 12, 400).';
plot(tm_, cm_, 'ko', 'MarkerFaceColor', 'k'); hold on
for N = 2:4
    tauN = fminbnd(@(tau) sum((R.A*kaszkad_E(tm_, N, tau) - cm_).^2), 1, 6);
    plot(tf, R.A*kaszkad_E(tf, N, tauN), 'LineWidth', 1.4)
end
grid on; xlabel('t [h]'); ylabel('c [kmol/m^3]'); legend('mérés', 'N = 2', 'N = 3', 'N = 4')
subplot(1,2,2); plot(tm_, R.E, 'o-', tm_, R.F, 's-', tm_, R.I, 'd-', tm_, R.Lambda, '^-', 'LineWidth', 1.2)
grid on; xlabel('t [h]'); legend('E', 'F', 'I', '\Lambda', 'Location', 'east'); ylim([0 1.05])
abra_mentes(f3, 'ch07_azonositas', [16 7]);

%% 7.4. példa – 2A -> B reakció a háromelemű kaszkádban és egy TKE-ben
% <<pelda4>>
k = 2.5;  cbe = 1;  B = 1;  Vossz = 3;            % m3/(kmol h), kmol/m3, m3/h, m3
pk = struct('B', B, 'V', Vossz/3, 'k', k, 'cbe', cbe);
pt = struct('B', B, 'V', Vossz,   'k', k, 'cbe', cbe);
tt = 0:0.01:8;
[~, ck] = ode45(@(t,c) kaszkad_reakcio(t, c, pk), tt, zeros(3,1), opts);
[~, ct] = ode45(@(t,c) kaszkad_reakcio(t, c, pt), tt, 0, opts);
fprintf('t = 8 h: kaszkád c1, c2, c3 = %s;  TKE c = %.4f kmol/m3\n', mat2str(ck(end,:), 4), ct(end));
% stacionárius állapot közvetlenül: tartályonként k*tau*c^2 + c - cin = 0
sst = @(cin, ti) (-1 + sqrt(1 + 4*k*ti*cin))/(2*k*ti);
c1 = sst(cbe, 1); c2 = sst(c1, 1); c3 = sst(c2, 1);  cT = sst(cbe, 3);
fprintf('stacionárius: kaszkád %.4f -> %.4f -> %.4f (X = %.1f %%);  TKE %.4f (X = %.1f %%)\n', ...
    c1, c2, c3, 100*(1 - c3/cbe), cT, 100*(1 - cT/cbe));
% <<pelda4_vege>>
f4 = figure('Visible', 'off');
plot(tt, ck, tt, ct, 'k--', 'LineWidth', 1.5); grid on
xlabel('t [h]'); ylabel('c_A [kmol/m^3]'); legend('K1', 'K2', 'K3', 'TKE', 'Location', 'east')
abra_mentes(f4, 'ch07_reakcio', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 7.1. feladat – holttér
V = 3; Bf = 1; tmert = 2.4;
fprintf('7.1: V/B = %.2f h, t_átl = %.2f h -> aktív térfogat %.2f m3, holttér %.0f %%\n', ...
    V/Bf, tmert, Bf*tmert, 100*(1 - Bf*tmert/V));
% 7.2. feladat – kombinált modell (dugóáram + TKE sorba kötve) a momentumok módszerével
tmk = sqrt(R.s2);  tpk = R.tm - tmk;               % t_átl = t_p + t_m,  s2 = t_m^2
Jk = sum((kombinalt_E(tm_, [0 tpk tmk], R.A) - cm_).^2);
fprintf('7.2: t_m = %.4f h, t_p = %.4f h, négyzetes hibaösszeg = %.4f\n', tmk, tpk, Jk);
% 7.3. feladat – az axiális diszperziós modell Peclet-száma (zárt–zárt rendszer)
s2th = R.s2/R.tm^2;
Pe = fzero(@(Pe) 2/Pe - 2/Pe^2*(1 - exp(-Pe)) - s2th, [0.5 50]);
fprintf('7.3: dimenziótlan szórásnégyzet = %.4f -> Pe = %.3f\n', s2th, Pe);
% 7.4. feladat – szegregált modell: a mért E(t) és a szakaszos reaktor megoldása
cszak = @(t) cbe./(1 + k*cbe*t);
tf = linspace(0, 40, 40001).';
cseg = trapz(tf, cszak(tf).*kaszkad_E(tf, 3, 3));
cseg_mert = trapz(tm_, cszak(tm_).*R.E);
cPFR = cszak(3);
fprintf('7.4: szegregált (N = 3): c = %.4f;  szegregált (mért E): c = %.4f;  dugóáram: c = %.4f kmol/m3\n', ...
    cseg, cseg_mert, cPFR);
% 7.5. feladat – hány tartály kell, hogy a kilépő koncentráció 0,15 kmol/m3 alá menjen (tau = 3 h)?
cN = zeros(1, 10);
for N = 1:10
    c = cbe; for i = 1:N, c = sst(c, 3/N); end
    cN(N) = c;
end
Nmin = find(cN < 0.15, 1);
fprintf('7.5: c(N) = %s;  legalább N = %d tartály kell (c = %.4f)\n', mat2str(cN(1:6), 4), Nmin, cN(Nmin));
