%% 16. fejezet – Kétfázisú berendezések modellezése és tervezése
% A könyv 16.1–16.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch16 mappából:
%   >> fejezet16_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 16.1. példa – fajlagos határfelület buborékméret-eloszlásból
% <<pelda1>>
dm = 3;  sd = 1;  epsG = 0.15;                   % mm, mm, gáztérfogat-hányad
Ed2 = dm^2 + sd^2;  Ed3 = dm^3 + 3*dm*sd^2;      % a normális eloszlás 2. és 3. momentuma
Fe = pi*Ed2;  Ve = pi/6*Ed3;                     % átlagos felület [mm2] és térfogat [mm3]
n = epsG/(Ve*1e-9);  omega = n*Fe*1e-6;          % db/m3, m2/m3
d32 = Ed3/Ed2;
fprintf('<Fe> = %.2f mm2, <Ve> = %.2f mm3, n = %.4g db/m3\n', Fe, Ve, n);
fprintf('omega = n<Fe> = %.1f m2/m3;  d32 = %.2f mm\n', omega, d32);
fprintf('6 epsG/d32 = %.1f m2/m3;  6 epsG/<d> = %.1f m2/m3\n', 6*epsG/(d32*1e-3), 6*epsG/(dm*1e-3));
rng(1);  d = dm + sd*randn(1e6, 1);  d = d(d > 0);  % Monte-Carlo ellenőrzés (negatív méretek nélkül)
fprintf('Monte-Carlo: omega = %.1f m2/m3\n', 6*epsG*mean(d.^2)/mean(d.^3)*1e3);
% <<pelda1_vege>>

%% 16.2. példa – kevert reaktor anyagmérlege és naiv térfogatbecslése
% <<pelda2>>
s = oxidacio_adatok();
NA = s.nu*s.termeles;                               % elfogyó O2 [kmol/h]
pAki = @(cA) s.pAbe - (NA + s.L*cA)*s.pt/s.G;       % a gázfázis O2-mérlegéből
cs = fzero(@(c) c - pAki(c)/s.H, 4e-3);            % ha a folyadék telített lenne
VFnaiv = s.termeles/(s.k*cs);
fprintf('O2-igény %.2f kmol/h, kilépő pA = %.3f bar, c* = %.2f mol/m3\n', NA, pAki(cs), cs*1e3);
fprintf('naiv (telített folyadék) folyadéktérfogat: VF = %.2f m3\n', VFnaiv);
Ha = sqrt(s.k/3600*s.D/3600)/(s.betaL/3600);
fprintf('Hatta-szám: Ha = %.3f\n', Ha);
% <<pelda2_vege>>

%% 16.3. példa – kevert reaktor tervezése anyagátadással
% <<pelda3>>
epsG = 0.336;  omega = 2089;                       % a keverési korrelációkból (N = 4,1 1/s)
bw = s.betaL*omega;                                % 1/h
% ismeretlenek: cA (folyadék) és V (diszperzió térfogata); a gáz TKE, pA = pAki(cA)
F = @(cA) bw*s.termeles/(s.k*cA*(1 - epsG))*(pAki(cA)/s.H - cA) - (NA + s.L*cA);
cA = fzero(F, [1e-4 cs*0.999]);
V = s.termeles/(s.k*cA*(1 - epsG));
fprintf('cA = %.2f mol/m3 (c* = %.2f), pA,ki = %.3f bar\n', cA*1e3, pAki(cA)/s.H*1e3, pAki(cA));
fprintf('V = %.2f m3 (VF = %.2f m3, VG = %.2f m3), dR = HR = %.2f m\n', ...
    V, V*(1 - epsG), V*epsG, (4*V/pi)^(1/3));
fprintf('átadás: %.2f kmol/h, reakció: %.2f kmol/h O2\n', bw*V*(pAki(cA)/s.H - cA), s.nu*s.k*cA*V*(1 - epsG));
% <<pelda3_vege>>

%% 16.4. példa – buborékoszlop: dugattyús gáz, kevert folyadék
% <<pelda4>>
dR = 2;  Q = pi*dR^2/4;  epsG = 0.137;  omega = 782;   % m, m2, -, m2/m3
nu = s.mu/s.rho;  Sc = nu/s.D;                         % m2/h, -
betaLb = 0.31*(9.81*3600^2*nu)^(1/3)*Sc^(-2/3);       % kis, merev felületű buborékok [m/h]
bw = betaLb*omega;
fprintf('Sc = %.1f, betaL = %.3e m/s (kis buborékok), Ha = %.3f\n', Sc, betaLb/3600, ...
    sqrt(s.k*s.D)/betaLb);
% gáz: (G/pt) dpA/dz = -bw Q (pA/H - cA)  ->  Z = G H/(bw Q pt) ln((pAbe - H cA)/(pAki - H cA))
Zgaz = @(cA) s.G*s.H/(bw*Q*s.pt)*log((s.pAbe - s.H*cA)/(pAki(cA) - s.H*cA));
Zfoly = @(cA) s.termeles/(s.k*cA*Q*(1 - epsG));        % folyadék: k cA Q Z (1-epsG) = termelés
cA = fzero(@(c) Zgaz(c) - Zfoly(c), [1e-4 pAki(cs)/s.H*0.999]);
Z = Zfoly(cA);
fprintf('cA = %.2f mol/m3, pA,ki = %.3f bar, Z = %.2f m, V = %.2f m3 (VF = %.2f m3)\n', ...
    cA*1e3, pAki(cA), Z, Q*Z, Q*Z*(1 - epsG));
zz = linspace(0, Z, 200);
pz = s.H*cA + (s.pAbe - s.H*cA)*exp(-bw*Q*s.pt/(s.G*s.H)*zz);
% <<pelda4_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); plot(zz, pz, 'LineWidth', 1.6); grid on
xlabel('z [m]'); ylabel('p_{O_2} [bar]'); title('O_2 parciális nyomása')
subplot(1, 2, 2); plot(zz, (pz/s.H - cA)*1e3, 'r', 'LineWidth', 1.6); grid on
xlabel('z [m]'); ylabel('c^* - c_A [mol/m^3]'); title('helyi hajtóerő')
abra_mentes(f1, 'ch16_buborekoszlop', [16 6.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 16.1. feladat – fajlagos felület
fprintf('16.1: omega = %.0f m2/m3 (epsG = 0,2; d32 = 2 mm); egyforma 3 mm-es buborékok, epsG = 0,15: %.0f m2/m3\n', ...
    6*0.2/2e-3, 6*0.15/3e-3);
% 16.2. feladat – kilépő O2 parciális nyomás 50 %-os légfelesleggel
G2 = NA*1.5/0.21;  pA2 = s.pAbe - NA*s.pt/G2;
fprintf('16.2: G = %.1f kmol/h, pA,ki = %.3f bar (folyadékkal távozó O2 nélkül)\n', G2, pA2);
% 16.3. feladat – a folyadékoldali ellenállás aránya, ha betaG = 0.01 m/s
cg = 0.21*s.pt/(0.08314*433);                       % O2 koncentráció a gázban [kmol/m3]
m = s.H/(0.08314*433);                              % cG = m cL (dimenziótlan)
RL = 1/(s.betaL/3600);  RG = 1/(m*0.01);
fprintf('16.3: m = %.2f, folyadékoldali ellenállás aránya %.2f %%\n', m, 100*RL/(RL + RG));
% 16.4. feladat – kétszeres sebességi együttható a 16.3. példában
k2 = 2*s.k;  epsG = 0.336;  omega = 2089;  bw = s.betaL*omega;
F2 = @(c) bw*s.termeles/(k2*c*(1 - epsG))*(pAki(c)/s.H - c) - (NA + s.L*c);
c2 = fzero(F2, [1e-4 cs*0.999]);  V2 = s.termeles/(k2*c2*(1 - epsG));
fprintf('16.4: k = %g 1/h: cA = %.2f mol/m3, V = %.2f m3 (naiv: %.2f m3)\n', k2, c2*1e3, V2, s.termeles/(k2*cs)/(1 - epsG));
% 16.5. feladat – a buborékoszlop érzékenysége a folyadékoldali átadási tényezőre
dR = 2;  Q = pi*dR^2/4;  epsG = 0.137;  omega = 782;
for bL = [betaLb s.betaL]
    bw = bL*omega;
    Zgaz = @(cA) s.G*s.H/(bw*Q*s.pt)*log((s.pAbe - s.H*cA)/(pAki(cA) - s.H*cA));
    Zfoly = @(cA) s.termeles/(s.k*cA*Q*(1 - epsG));
    c5 = fzero(@(c) Zgaz(c) - Zfoly(c), [1e-4 pAki(cs)/s.H*0.999]);
    fprintf('16.5: betaL = %.3e m/s: cA = %.2f mol/m3, Z = %.2f m, V = %.2f m3\n', bL/3600, c5*1e3, Zfoly(c5), Q*Zfoly(c5));
end
