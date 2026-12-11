%% 12. fejezet – Diszkrét elem módszer (DEM)
% A könyv 12.1–12.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch12 mappából:
%   >> fejezet12_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 12.1. példa – egyetlen részecske pattogása a padlón
% <<pelda1>>
g = 9.81;  R = 0.002;  rho = 1700;  k = 800;  e = 0.6;    % m/s2, m, kg/m3, N/m, -
m = rho*4/3*pi*R^3;                                        % kg
eta = dem_csillapitas(m, k, e);
tc = pi/sqrt(k/m - (eta/(2*m))^2);                         % az ütközés időtartama
fprintf('m = %.4e kg, eta = %.4e N s/m, ütközési idő t_c = %.3e s\n', m, eta, tc);
dt = 1e-4;  nl = 3000;  pz = 0.008;  vz = 0;               % s; ejtés 8 mm magasról
z = zeros(nl, 1);  w = zeros(nl, 1);
for i = 1:nl
    Fz = 0;
    if pz < R                                              % ütközés a padlóval
        delta = R - pz;
        Fz = k*delta - eta*vz;                             % rugó + csillapító
    end
    az = Fz/m - g;
    vz = vz + az*dt;                                       % sebesség (explicit Euler)
    pz = pz + vz*dt;                                       % pozíció (az új sebességgel)
    z(i) = pz;  w(i) = vz;
end
t = (1:nl).'*dt;
be = find(w(1:end-1) < 0 & w(2:end) >= 0);                 % a visszapattanás pillanatai (v előjelet vált)
ki = find(z(1:end-1) < R & z(2:end) >= R);                 % elválás a padlótól
cs = find(z(1:end-1) >= R & z(2:end) < R);                 % érintkezés kezdete
fprintf('1. ütközés: v_be = %.4f m/s, v_ki = %.4f m/s, e_mért = %.4f\n', ...
    w(cs(1)), w(ki(1)), -w(ki(1))/w(cs(1)));
fprintf('érintkezési idő a szimulációban: %.1e s (%d lépés)\n', (ki(1) - cs(1))*dt, ki(1) - cs(1));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
plot(t, z*1e3, 'LineWidth', 1.5); hold on; plot([0 t(end)], [R R]*1e3, 'k--'); grid on
xlabel('t [s]'); ylabel('z [mm]'); legend('a részecske középpontja', 'z = R (érintkezés)')
abra_mentes(f1, 'ch12_pattogas', [12 7]);

%% 12.2. példa – részecskék leülepedése egy dobozban
% <<pelda2>>
rng(2026);
N = 30;  s = struct('R', R, 'k', k, 'eta', eta, 'eta_pp', dem_csillapitas(m/2, k, e), ...
                    'fal', [-0.02 0.02 0]);
p = zeros(2, N);  db = 0;
while db < N                                               % átfedésmentes véletlen kezdőpozíciók
    q = [-0.018 + 0.036*rand; 0.01 + 0.04*rand];
    if db == 0 || all(sqrt(sum((p(:,1:db) - q).^2, 1)) > 2.2*R)
        db = db + 1;  p(:, db) = q;
    end
end
v = zeros(2, N);  p0 = p;
nl = 15000;  Ek = zeros(nl, 1);  Ep = zeros(nl, 1);
for i = 1:nl
    F = dem_erok(p, v, s);
    a = F/m + [0; -g];
    v = v + a*dt;
    p = p + v*dt;
    Ek(i) = 0.5*m*sum(v(:).^2);  Ep(i) = m*g*sum(p(2,:));
    if i == 3000, p3 = p; end
end
fprintf('t = %.1f s: mozgási energia = %.2e J (kezdeti helyzeti energia %.2e J)\n', ...
    nl*dt, Ek(end), m*g*sum(p0(2,:)));
fprintf('a legalsó és legfelső részecske magassága: %.2f és %.2f mm;  legnagyobb átfedés: %.1f µm\n', ...
    min(p(2,:))*1e3, max(p(2,:))*1e3, 1e6*max([0, 2*R - min(paronkenti_tavolsag(p))]));
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
cimek = {'t = 0', 't = 0,3 s', 't = 1,5 s'};  allas = {p0, p3, p};
th = linspace(0, 2*pi, 40);
for kk = 1:3
    subplot(1, 4, kk); hold on
    for jj = 1:N, fill(allas{kk}(1,jj)*1e3 + R*1e3*cos(th), allas{kk}(2,jj)*1e3 + R*1e3*sin(th), [0.2 0.6 0.3]); end
    plot([-20 -20 20 20], [55 0 0 55], 'k', 'LineWidth', 1.5); axis equal; axis([-21 21 -1 55])
    title(cimek{kk}); xlabel('x [mm]'); if kk == 1, ylabel('z [mm]'); end; box on
end
subplot(1, 4, 4); semilogy((1:nl)*dt, Ek, 'LineWidth', 1.3); grid on
xlabel('t [s]'); ylabel('E_{mozgási} [J]'); ylim([1e-10 1e-3])
abra_mentes(f2, 'ch12_doboz', [17 7]);

%% 12.3. példa – az időlépés hatása
% <<pelda3>>
for dtx = [tc/100, tc/20, tc/5, tc/2]
    pz = R; vz = -0.4;  emax = 0;                          % ütközés 0,4 m/s sebességgel
    for i = 1:round(5*tc/dtx)
        Fz = 0;
        if pz < R, Fz = k*(R - pz) - eta*vz; emax = max(emax, R - pz); end
        vz = vz + (Fz/m - g)*dtx;  pz = pz + vz*dtx;
        if pz >= R && vz > 0, break; end
    end
    fprintf('dt = t_c/%3.0f: e_mért = %.4f (beállított %.2f), legnagyobb átfedés = %.2f µm\n', ...
        tc/dtx, vz/0.4, e, emax*1e6);
end
% <<pelda3_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 12.1. feladat – csillapítás különböző restitúciós együtthatókra
for ex = [0.9 0.6 0.3]
    fprintf('12.1: e = %.1f: eta = %.4e N s/m, eta/(2 sqrt(m k)) = %.4f\n', ex, dem_csillapitas(m, k, ex), ...
        dem_csillapitas(m, k, ex)/(2*sqrt(m*k)));
end
% 12.2. feladat – a legnagyobb átfedés 8 mm-ről ejtve, csillapítás nélkül
v0 = sqrt(2*g*(0.008 - R));
fprintf('12.2: v0 = %.4f m/s, delta_max = v0 sqrt(m/k) = %.2f µm (%.2f %% R)\n', v0, v0*sqrt(m/k)*1e6, 100*v0*sqrt(m/k)/R);
% 12.3. feladat – merevebb rugó: k = 1e5 N/m
k2 = 1e5;  eta2 = dem_csillapitas(m, k2, e);  tc2 = pi/sqrt(k2/m - (eta2/(2*m))^2);
fprintf('12.3: k = 1e5 N/m: t_c = %.3e s, javasolt dt <= t_c/20 = %.2e s\n', tc2, tc2/20);
% 12.4. feladat – visszapattanási magasságok aránya
fprintf('12.4: h2/h1 = e^2 = %.2f;  az n-edik pattanás: h_n = h0 e^(2n)\n', e^2);
% 12.5. feladat – csúszás lejtőn (Coulomb-súrlódás)
mu = 0.4;
fprintf('12.5: a csúszás határszöge arctan(mu) = %.2f fok\n', atand(mu));

