%% 13. fejezet – Gáz–szilárd kétfázisú áramlások, CFD-DEM
% A könyv 13.1–13.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch13 mappából:
%   >> fejezet13_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 13.1. példa – a gázfázis: egydimenziós összenyomható áramlás (MacCormack)
% <<pelda1>>
s = struct('N', 100, 'dx', 0.005, 'rho0', 1.25, 'p0', 1e5, 'vbe', 10, ...
           'gamma', 1.4, 'CFL', 0.5, 'nlepes', 800);
c0 = sqrt(s.gamma*s.p0/s.rho0);                     % hangsebesség
fprintf('hangsebesség c = %.1f m/s, időlépés kb. %.2e s\n', c0, s.CFL*s.dx/(c0 + s.vbe));
eredm = zeros(3, 4);
for i = 1:3
    nlep = [100 300 800];  s.nlepes = nlep(i);
    [x, rho, v, p, t] = maccormack_1d(s);
    eredm(i, :) = [t*1e3, v(50), (p(2) - s.p0), max(abs(v - s.vbe))];
    fprintf('%4d lépés (t = %.3f ms): v(x = 0,25 m) = %6.2f m/s, p(be) - p(ki) = %7.1f Pa\n', ...
        s.nlepes, t*1e3, v(50), p(2) - s.p0);
    V{i} = v;  P{i} = p;                             %#ok<SAGROW>
end
fprintf('akusztikus becslés: Delta p = rho c v = %.1f Pa\n', s.rho0*c0*s.vbe);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); hold on; for i = 1:3, plot(x, V{i}, 'LineWidth', 1.4); end
grid on; box on; xlabel('x [m]'); ylabel('v [m/s]'); legend('100 lépés', '300 lépés', '800 lépés', 'Location', 'southwest')
subplot(1,2,2); hold on; for i = 1:3, plot(x, (P{i} - s.p0)/1e3, 'LineWidth', 1.4); end
grid on; box on; xlabel('x [m]'); ylabel('p - p_0 [kPa]')
abra_mentes(f1, 'ch13_maccormack', [16 7]);

%% 13.2. példa – töltött ágy nyomásesése és a minimális fluidizációs sebesség
% <<pelda2>>
d = 0.5e-3;  rhop = 2600;  rhog = 1.2;  mu = 1.8e-5;  epsmf = 0.40;   % homok levegőben
dpG = (1 - epsmf)*(rhop - rhog)*9.81;               % a szemcsék látszólagos súlya / térfogat [Pa/m]
Umf = fzero(@(U) ergun(U, epsmf, d, mu, rhog) - dpG, [1e-4 1]);
Ar = rhog*(rhop - rhog)*9.81*d^3/mu^2;              % Archimedes-szám
Remf = sqrt(33.7^2 + 0.0408*Ar) - 33.7;              % Wen–Yu-összefüggés
fprintf('súly/térfogat = %.0f Pa/m;  U_mf (Ergun) = %.4f m/s\nAr = %.0f,  U_mf (Wen–Yu) = %.4f m/s\n', ...
    dpG, Umf, Ar, Remf*mu/(rhog*d));
H = 0.5;                                             % m, az ágy magassága minimális fluidizációnál
U = linspace(0, 3*Umf, 300);
dp = min(ergun(U, epsmf, d, mu, rhog), dpG)*H;       % fluidizáció után a nyomásesés állandó
fprintf('fluidizált ágy nyomásesése: %.0f Pa (%.0f mbar)\n', dpG*H, dpG*H/100);
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
plot(U*100, dp/1e3, 'LineWidth', 1.6); hold on; plot([Umf Umf]*100, [0 dpG*H/1e3*1.1], 'k--'); grid on
xlabel('U [cm/s]'); ylabel('\Delta p [kPa]'); text(Umf*100*1.05, dpG*H/1e3*0.5, 'U_{mf}')
abra_mentes(f2, 'ch13_fluidizacio', [10 7]);

%% 13.3. példa – egyetlen részecske gázáramban (egyirányú CFD–DEM csatolás)
% <<pelda3>>
sp = struct('d', d, 'rhop', rhop, 'rhog', rhog, 'mu', mu, 'u', 0);
vt = fzero(@(v) [0 1]*reszecske_drag(0, [0; -v], sp), [0.01 20]);    % ülepedési (végső) sebesség
fprintf('ülepedési sebesség nyugvó gázban: %.4f m/s (Re = %.1f)\n', vt, rhog*vt*d/mu);
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
for u = [0.5*vt, 1.5*vt]
    sp.u = u;
    [t, y] = ode45(@(t, y) reszecske_drag(t, y, sp), [0 1], [0; 0], opts);
    fprintf('u = %.3f m/s: v(1 s) = %+.4f m/s, z(1 s) = %+.3f m\n', u, y(end,2), y(end,1));
    T3{(u > vt) + 1} = t;  Y3{(u > vt) + 1} = y;      %#ok<SAGROW>
end
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
plot(T3{1}, Y3{1}(:,2), T3{2}, Y3{2}(:,2), 'LineWidth', 1.5); grid on
xlabel('t [s]'); ylabel('v_z [m/s]'); legend('u = 0,5 v_t', 'u = 1,5 v_t', 'Location', 'east')
abra_mentes(f3, 'ch13_reszecske', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 13.1. feladat – CFL-időlépés
fprintf('13.1: dt = CFL dx/(|v| + c) = %.3e s; 800 lépés kb. %.2f ms\n', 0.5*0.005/(10 + c0), 800*0.5*0.005/(10 + c0)*1e3);
% 13.2. feladat – U_mf különböző szemcseméretekre
for dx = [0.1e-3 0.5e-3 2e-3]
    U2 = fzero(@(U) ergun(U, epsmf, dx, mu, rhog) - dpG, [1e-6 10]);
    fprintf('13.2: d = %.1f mm: U_mf = %.4f m/s\n', dx*1e3, U2);
end
% 13.3. feladat – a Stokes-tartomány ellenőrzése
vS = (rhop - rhog)*9.81*d^2/(18*mu);
fprintf('13.3: Stokes-sebesség %.3f m/s (Re = %.1f) – a Stokes-törvény itt nem érvényes\n', vS, rhog*vS*d/mu);
% 13.4. feladat – nyomásesés álló ágyban U = U_mf/2 mellett, eps = 0,40 és 0,45
fprintf('13.4: dp/L = %.0f Pa/m (eps = 0,40), %.0f Pa/m (eps = 0,45)\n', ...
    ergun(Umf/2, 0.40, d, mu, rhog), ergun(Umf/2, 0.45, d, mu, rhog));
% 13.5. feladat – fluidizált ágy tömegéből a nyomásesés
mtot = 50;  A = 0.1;                                 % kg, m2
fprintf('13.5: dp = m g/A = %.0f Pa (a felhajtóerővel korrigálva %.0f Pa)\n', mtot*9.81/A, mtot*9.81/A*(1 - rhog/rhop));
