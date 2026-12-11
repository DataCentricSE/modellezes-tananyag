%% 21. fejezet – Katalitikus csőreaktor: metanolszintézis LHHW-kinetikával
% A könyv 21.1–21.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch21 mappából:
%   >> fejezet21_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));
nevek = {'CO', 'CO2', 'H2', 'H2O', 'CH3OH'};
F0 = 36500*[0.10 0.08 0.80 0.004 0.016];        % betáplálás [kmol/h] (szemléltető összetétel)
Nt = 7900;  L = 12;  D = 0.04;  rhop = 1775;  epsb = 0.4;
W = Nt*pi*D^2/4*L*rhop*(1 - epsb);               % katalizátortömeg [kg]

%% 21.1. példa – a sebességi egyenlet Aspen-paraméterei
% <<pelda1>>
tagok = {'r1 hajtóerő, előre', 1.07e-13, 4413.76;  'r1 hajtóerő, vissza', 4.182e7, -2645.966;
         'r2 hajtóerő, előre', 122, -11398.24;     'r2 hajtóerő, vissza', 1.1412, -6624.98;
         'adszorpció, H2O/H2', 3453.38, 0;         'adszorpció, H2^0,5', 1.578e-3, 2068.44;
         'adszorpció, H2O', 6.62e-16, 14928.915};
fprintf('%-22s %12s %10s\n', 'tag', 'A = ln k0', 'B [K]');
for i = 1:size(tagok, 1)
    fprintf('%-22s %12.4f %10.2f\n', tagok{i, 1}, log(tagok{i, 2}), tagok{i, 3});
end
T = 523.15;
K1 = 1.07e-13*exp(4413.76/T)/(4.182e7*exp(-2645.966/T));  K2 = 122*exp(-11398.24/T)/(1.1412*exp(-6624.98/T));
fprintf('250 °C: K1 = kf/kb = %.3e Pa^-2, K2 = %.4f\n', K1, K2);
% <<pelda1_vege>>

%% 21.2. példa – a reaktor 250 °C-on és 150 bar nyomáson
% <<pelda2>>
fprintf('katalizátortömeg: W = %.0f kg\n', W);
[xi, F] = metanol_futtat(F0, 523.15, 150e5, W, linspace(0, 1, 121));
Fe = F(end, :);
fprintf('%-6s %10s %10s\n', '', 'be [kmol/h]', 'ki [kmol/h]');
for i = 1:5, fprintf('%-6s %10.0f %10.0f\n', nevek{i}, F0(i), Fe(i)); end
XCO2 = 1 - Fe(2)/F0(2);  XC = 1 - (Fe(1) + Fe(2))/(F0(1) + F0(2));
fprintf('CO2-konverzió %.3f, (CO+CO2)-konverzió %.3f, szelektivitás S = yCH3OH/yCO = %.2f\n', XCO2, XC, Fe(5)/Fe(1));
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
y = F./sum(F, 2);
plot(xi*L, y(:, [1 2 4 5]), 'LineWidth', 1.6); grid on
xlabel('z [m]'); ylabel('móltört'); legend(nevek([1 2 4 5]), 'Location', 'east')
abra_mentes(f1, 'ch21_profil', [10 7]);

%% 21.3. példa – érzékenységvizsgálat: hőmérséklet és nyomás
% <<pelda3>>
TC = 200:10:280;  PB = 50:20:150;  S = zeros(numel(PB), numel(TC));  YM = S;
for i = 1:numel(PB)
    for j = 1:numel(TC)
        [~, Fk] = metanol_futtat(F0, TC(j) + 273.15, PB(i)*1e5, W);
        S(i, j) = Fk(end, 5)/Fk(end, 1);  YM(i, j) = Fk(end, 5);
    end
end
[Smax, imax] = max(S(:));  [ii, jj] = ind2sub(size(S), imax);
fprintf('a legnagyobb szelektivitás: S = %.2f (T = %d °C, P = %d bar)\n', Smax, TC(jj), PB(ii));
fprintf('T [°C]:      %s\n', sprintf('%6d', TC));
for i = 1:numel(PB), fprintf('P = %3d bar: %s\n', PB(i), sprintf('%6.2f', S(i, :))); end
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
plot(TC, S, 'o-', 'LineWidth', 1.3); grid on; xlabel('T [°C]'); ylabel('S = y_{CH_3OH}/y_{CO}')
legend(arrayfun(@(p) sprintf('%d bar', p), PB, 'UniformOutput', false), 'Location', 'eastoutside')
abra_mentes(f2, 'ch21_erzekenyseg', [12 7.5]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
fprintf('21.1: ln(3453.38) = %.4f, ln(1.578e-3) = %.4f, ln(6.62e-16) = %.4f\n', log(3453.38), log(1.578e-3), log(6.62e-16));
dH = [-49.5e3 41.2e3];                               % kJ/kmol
xi1 = Fe(5) - F0(5);  xi2 = Fe(1) - F0(1);           % reakciókoordináták (a 2. reakció visszafelé fut)
Q = (xi1*dH(1) + xi2*dH(2))/3600/1e3;                % MW
fprintf('21.2: reakciókoordináták: xi1 = %.0f, xi2 = %.0f kmol/h; hőfejlődés: %.1f MW (elvonandó)\n', xi1, xi2, -Q);
fprintf('21.3: a K2 egyensúlyi állandó: 220 °C: %.4f, 280 °C: %.4f\n', ...
    122*exp(-11398.24/493.15)/(1.1412*exp(-6624.98/493.15)), 122*exp(-11398.24/553.15)/(1.1412*exp(-6624.98/553.15)));
W2 = 8500*pi*D^2/4*12.9*rhop*(1 - epsb);  F2 = 39000*[0.10 0.08 0.80 0.004 0.016];
[~, Fk] = metanol_futtat(F2, 523.15, 150e5, W2);
fprintf('21.4: 39000 kmol/h, 12,9 m, 8500 cső: CH3OH = %.0f kmol/h, S = %.2f\n', Fk(end, 5), Fk(end, 5)/Fk(end, 1));
COl = [500 1000 2000 3650];  S5 = zeros(size(COl));
for i = 1:numel(COl)
    Fc = F0;  Fc(1) = COl(i);
    [~, Fk] = metanol_futtat(Fc, 523.15, 150e5, W);  S5(i) = Fk(end, 5)/Fk(end, 1);
end
fprintf('21.5: CO a betáplálásban [kmol/h]: %s\n      S:                         %s\n', sprintf('%7.0f', COl), sprintf('%7.2f', S5));
