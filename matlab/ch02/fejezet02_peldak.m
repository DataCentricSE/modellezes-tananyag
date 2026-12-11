%% 2. fejezet – Mérlegegyenletek, diszkrét és folytonos rendszerek
% A könyv 2.1–2.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch02 mappából:
%   >> fejezet02_peldak
% A szkript a könyv ábráit a konyv/abrak mappába menti.
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

%% 2.1. példa – keverőtartály változó térfogattal
% <<pelda1>>
p = struct('qbe', 0.010, 'qki', 0.006, 'cbe', 50);   % m3/s, m3/s, kg/m3
V0 = 2;  Vmax = 5;                                    % m3
ttel = (Vmax - V0)/(p.qbe - p.qki);                   % a megtelés ideje (s)
[t, Y] = ode45(@(t,y) keverotartaly(t, y, p), linspace(0, ttel, 751), [V0; 0], opts);
c = Y(:,2)./Y(:,1);                                   % koncentráció (kg/m3)
dq = p.qbe - p.qki;
can = p.cbe*(1 - (V0./(V0 + dq*t)).^(p.qbe/dq));      % zárt alakú megoldás
fprintf('megtelés: t = %.0f s;  c(t) = %.4f kg/m3 (zárt alak: %.4f)\n', ttel, c(end), can(end));
for ti = [100 300 500]
    fprintf('t = %3d s:  V = %.2f m3,  c = %.4f kg/m3\n', ti, interp1(t, Y(:,1), ti), interp1(t, c, ti));
end
fprintf('max. eltérés a zárt alaktól: %.1e kg/m3\n', max(abs(c - can)));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); plot(t, c, 'LineWidth', 1.6); hold on; plot(t, can, 'k:', 'LineWidth', 1.4)
grid on; xlabel('t [s]'); ylabel('c [kg/m^3]'); legend('ode45', 'zárt alak', 'Location', 'southeast')
subplot(1,2,2); plot(t, Y(:,1), 'LineWidth', 1.6); grid on; xlabel('t [s]'); ylabel('V [m^3]')
abra_mentes(f1, 'ch02_keverotartaly', [15 7]);

%% 2.2. példa – tartálykaszkád és csőreaktor
% <<pelda2>>
Da = 2;                                   % Damköhler-szám: k*tau (teljes tartózkodási idő)
N  = [1 2 3 5 10 20 50];
XN = 1 - (1 + Da./N).^(-N);               % N egyforma TKE sorban
Xcso = 1 - exp(-Da);                      % dugattyúszerű csőreaktor
fprintf('N = %s\nX = %s\ncsőreaktor: X = %.4f\n', mat2str(N), mat2str(XN, 4), Xcso);
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
subplot(1,2,1)
Nf = 1:50;  semilogx(Nf, 1 - (1 + Da./Nf).^(-Nf), 'o-', 'MarkerSize', 3, 'LineWidth', 1.2); hold on
semilogx([1 50], Xcso*[1 1], 'k--', 'LineWidth', 1.2); grid on
xlabel('N (tartályok száma)'); ylabel('X'); legend('kaszkád', 'csőreaktor', 'Location', 'southeast')
subplot(1,2,2)
zf = linspace(0, 1, 200);  plot(zf, exp(-Da*zf), 'k', 'LineWidth', 1.6); hold on
for n = [2 5]
    stairs([0 (1:n)/n], [1 (1 + Da/n).^(-(1:n))], 'LineWidth', 1.2);
end
grid on; xlabel('z/L, ill. i/N'); ylabel('c/c_{be}'); legend('csőreaktor', 'N = 2', 'N = 5')
abra_mentes(f2, 'ch02_kaszkad', [16 7]);

%% 2.3. példa – csőreaktor axiális diszperzióval
% <<pelda3>>
Pe = [0.1 1 5 20 100];
for i = 1:numel(Pe)
    [~, cz] = axialis_diszperzio(Pe(i), Da, 400);
    fprintf('Pe = %5.1f:  X (véges diff.) = %.4f,  X (zárt alak) = %.4f,  c(0) = %.4f\n', ...
        Pe(i), 1 - cz(end), wehner_wilhelm(Pe(i), Da), cz(1));
end
for n = [50 100 200 400]
    [~, cz] = axialis_diszperzio(5, Da, n);
    fprintf('Pe = 5, n = %3d:  X = %.5f\n', n, 1 - cz(end));
end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
for i = 1:numel(Pe)
    [z, cz] = axialis_diszperzio(Pe(i), Da, 400);
    plot(z, cz, 'LineWidth', 1.4); hold on
end
plot(zf, exp(-Da*zf), 'k--', 'LineWidth', 1.2); grid on
xlabel('z/L'); ylabel('c/c_{be}')
legend('Pe = 0,1', 'Pe = 1', 'Pe = 5', 'Pe = 20', 'Pe = 100', 'dugattyúszerű', 'Location', 'northeast')
abra_mentes(f3, 'ch02_diszperzio', [15 7.5]);

%% 2.4. példa – fűtött keverőtartály energiamérlege
% <<pelda4>>
rho = 1000;  cp = 4180;  V = 2;           % kg/m3, J/(kg K), m3
q = 0.002;  Tbe = 15;  Tk = 15;           % m3/s, °C, °C
UA = 800;  Q = 150e3;                     % W/K, W
w   = q*rho*cp + UA;                      % W/K
Tss = (q*rho*cp*Tbe + UA*Tk + Q)/w;       % stacionárius hőmérséklet
tau = rho*cp*V/w;                         % időállandó
[t4, T4] = ode45(@(t,T) (q*rho*cp*(Tbe - T) + Q - UA*(T - Tk))/(rho*cp*V), [0 6000], Tbe, opts);
fprintf('Tss = %.2f °C,  tau = %.1f s,  t95 = %.0f s,  T(6000 s) = %.2f °C\n', ...
    Tss, tau, tau*log(20), T4(end));
% <<pelda4_vege>>
f4 = figure('Visible', 'off');
plot(t4, T4, 'LineWidth', 1.6); hold on; plot([0 6000], Tss*[1 1], 'k--')
grid on; xlabel('t [s]'); ylabel('T [°C]'); legend('T(t)', 'T_s', 'Location', 'southeast')
abra_mentes(f4, 'ch02_futes', [15 6.5]);

%% A feladatok ellenőrző számításai
% 2.1. feladat
p2 = p;  p2.qki = 0.008;  dq2 = p2.qbe - p2.qki;  tt2 = (Vmax - V0)/dq2;
[~, Y2] = ode45(@(t,y) keverotartaly(t, y, p2), [0 tt2], [V0; 0], opts);
fprintf('\n2.1: megtelés: %.0f s, c = %.3f kg/m3\n', tt2, Y2(end,2)/Y2(end,1));
% 2.2. feladat
Nk = find(1 - (1 + Da./(1:200)).^(-(1:200)) >= 0.98*Xcso, 1);
fprintf('2.2: N = %d tartály kell (X = %.4f, a csőreaktor 98%%-a: %.4f)\n', ...
    Nk, 1 - (1 + Da/Nk)^(-Nk), 0.98*Xcso);
% 2.3. feladat
[~, c23] = axialis_diszperzio(2, 1, 400);
fprintf('2.3: X = %.4f (zárt alak: %.4f), TKE: %.4f, csőreaktor: %.4f\n', ...
    1 - c23(end), wehner_wilhelm(2, 1), 1/(1 + 1), 1 - exp(-1));
% 2.4. feladat
Q40 = w*40 - (q*rho*cp*Tbe + UA*Tk);
fprintf('2.4: Q = %.0f W kell 40 °C-hoz; t95 = %.0f s\n', Q40, tau*log(20));
