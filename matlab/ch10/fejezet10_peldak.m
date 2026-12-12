%% 10. fejezet – Szemcsemodellek
% A könyv 10.1–10.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch10 mappából:
%   >> fejezet10_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 10.1. példa – változó méretű szemcse: oldódás szakaszos tartályban
% <<pelda1>>
p = struct('k', 2e-5, 'M', 0.1, 'rho', 2000, 'cs', 1000, 'V', 1, 'm0', 50);
r0 = 0.5e-3;                                         % m
p.Nsz = p.m0/(p.rho*4/3*pi*r0^3);                    % a szemcsék száma
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-14, 'Events', @oldodas_esemeny);
[t, r, te] = ode45(@(t, r) oldodas(t, r, p), [0 2000], r0, opts);
c = (p.m0 - p.Nsz*p.rho*4/3*pi*max(r, 0).^3)/(p.M*p.V);
fprintf('szemcseszám = %.3e;  teljes oldódás: t = %.1f s;  végső c = %.1f mol/m3\n', p.Nsz, te, c(end));
fprintf('állandó (c = 0) hajtóerővel: t = rho*r0/(beta*M*c*) = %.1f s\n', p.rho*r0/(p.k*p.M*p.cs));
t50 = interp1(r, t, r0/2);                        % r(t) szigorúan csökkenő, így invertálható
c50 = (p.m0 - p.Nsz*p.rho*4/3*pi*(r0/2)^3)/(p.M*p.V);
fprintf('a sugár felére csökken: t = %.1f s (c = %.1f mol/m3)\n', t50, c50);
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); plot(t, r*1e3, 'LineWidth', 1.6); grid on; xlabel('t [s]'); ylabel('r [mm]')
subplot(1,2,2); plot(t, c, 'LineWidth', 1.6); grid on; xlabel('t [s]'); ylabel('c [mol/m^3]')
abra_mentes(f1, 'ch10_oldodas', [16 6.5]);

%% 10.2. példa – kifogyó mag modell: a meghatározó ellenállás
% <<pelda2>>
rhoB = 2e4;  Rm = 5e-3;  b = 1;  cA = 10;            % mol/m3, m, -, mol/m3
kg = 0.05;  De = 2e-6;  ks = 0.02;                   % m/s, m2/s, m/s
tau = [rhoB*Rm/(3*b*kg*cA), rhoB*Rm^2/(6*b*De*cA), rhoB*Rm/(b*ks*cA)];
fprintf('tau_film = %.1f s, tau_hamu = %.1f s, tau_reakció = %.1f s;  összesen %.1f s\n', tau, sum(tau));
X = [0.5 0.9 0.99].';
T = magmodell(X, tau);
for i = 1:numel(X)
    fprintf('X = %.2f: film %6.1f s, hamu %7.1f s, reakció %6.1f s, együtt %7.1f s\n', X(i), T(i,:));
end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
Xg = linspace(0, 1, 201).';  Tg = magmodell(Xg, tau);
plot(Tg, Xg, 'LineWidth', 1.5); grid on; xlabel('t [s]'); ylabel('X_B')
legend('csak film', 'csak hamuréteg', 'csak reakció', 'együtt', 'Location', 'southeast')
abra_mentes(f2, 'ch10_magmodell', [10 7]);

%% 10.3. példa – kvázihomogén szemcse: hatásossági tényező
% <<pelda3>>
R = 3e-3;  D = 1e-6;  kr = 1;  cs = 1;               % m, m2/s, 1/s, mol/m3
phi = R*sqrt(kr/D);
[rr, cc] = gomb_fd(R, kr, D, cs, 400);
N = 4*pi*R^2*D*(3*cc(end) - 4*cc(end-1) + cc(end-2))/(2*(rr(2) - rr(1)));   % a felületen belépő áram
N0 = 4/3*pi*R^3*kr*cs;                               % pórusdiffúzió nélkül
fprintf('phi = %.2f;  eta: véges diff. %.4f, analitikus %.4f\nc(0)/cs: véges diff. %.4f, analitikus %.4f\n', ...
    phi, N/N0, hatasossag(phi, 'gomb'), cc(1), phi/sinh(phi));
% <<pelda3_vege>>
f3 = figure('Visible', 'off');
subplot(1,2,1); plot(rr*1e3, cc, 'LineWidth', 1.6); hold on
plot(rr*1e3, R*sinh(phi*rr/R)./(rr*sinh(phi)), 'k--', 'LineWidth', 1.2); grid on
xlabel('r [mm]'); ylabel('c/c_s'); legend('véges differencia', 'analitikus', 'Location', 'southeast')
subplot(1,2,2); Phi = logspace(-1, 2, 200);
loglog(Phi, hatasossag(Phi, 'lap'), Phi, hatasossag(3*Phi, 'gomb'), 'LineWidth', 1.6); hold on
loglog(Phi, 1./Phi, 'k:'); grid on; ylim([0.01 1.2])
xlabel('\Phi (általánosított Thiele-modulus)'); ylabel('\eta'); legend('lap', 'gömb', '1/\Phi', 'Location', 'southwest')
abra_mentes(f3, 'ch10_hatasossag', [16 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 10.1. feladat – mennyi anyag oldódik fel, ha a telítési koncentráció csak 300 mol/m3?
p2 = p;  p2.cs = 300;
[t2, r2] = ode45(@(t, r) oldodas(t, r, p2), [0 10000], r0, odeset('RelTol', 1e-8, 'AbsTol', 1e-12));
c2 = (p2.m0 - p2.Nsz*p2.rho*4/3*pi*r2.^3)/(p2.M*p2.V);
req = r0*(1 - p2.cs*p2.M*p2.V/p2.m0)^(1/3);         % egyensúlyi sugár az anyagmérlegből
fprintf('10.1: c* = 300: r(10000 s) = %.4f mm (egyensúly %.4f mm), c = %.2f mol/m3, feloldódott hányad = %.3f\n', ...
    r2(end)*1e3, req*1e3, c2(end), 1 - (r2(end)/r0)^3);
% 10.2. feladat – fele akkora szemcsék
tau2 = [rhoB*(Rm/2)/(3*b*kg*cA), rhoB*(Rm/2)^2/(6*b*De*cA), rhoB*(Rm/2)/(b*ks*cA)];
fprintf('10.2: R = 2,5 mm: tau = %s s, összesen %.1f s (arány %.3f)\n', mat2str(tau2, 4), sum(tau2), sum(tau2)/sum(tau));
% 10.3. feladat – konverzió 1000 s után
Xk = fzero(@(x) magmodell(x, tau)*[0;0;0;1] - 1000, [0.01 0.999]);
fprintf('10.3: t = 1000 s: X = %.4f\n', Xk);
% 10.4. feladat – legnagyobb szemcseméret eta >= 0,9 esetén
phi9 = fzero(@(f) hatasossag(f, 'gomb') - 0.9, [0.1 5]);
fprintf('10.4: phi = %.4f -> R_max = %.3f mm\n', phi9, phi9/sqrt(kr/D)*1e3);
% 10.5. feladat – lap és gömb azonos általánosított modulusnál
fprintf('10.5: Phi = 1: lap %.4f, gömb %.4f;  Phi = 5: lap %.4f, gömb %.4f\n', ...
    hatasossag(1, 'lap'), hatasossag(3, 'gomb'), hatasossag(5, 'lap'), hatasossag(15, 'gomb'));
