%% 14. fejezet – Fluid–fluid anyagátadás: film-, penetrációs és felületmegújulási elmélet
% A könyv 14.1–14.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch14 mappából:
%   >> fejezet14_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 14.1. példa – a film dinamikus modellje és a kvázistacionárius közelítés
% <<pelda1>>
p = struct('D', 2e-9, 'l', 5e-3, 'cs', 1, 'n', 20, 'dt', 0.5);   % m2/s, m, mol/l
f1 = figure('Visible', 'off');
dlista = [0.1e-3 0.5e-3];
for i = 1:2
    p.delta = dlista(i);  beta = p.D/p.delta;  p.tveg = 5*p.l/beta;
    [t, cF, prof] = film_dinamikus(p);
    cq = p.cs*(1 - exp(-beta/p.l*t));                % kvázistacionárius modell
    fprintf('delta = %.1f mm: beta = %.1e m/s, tau = l/beta = %.0f s, delta^2/D = %.1f s\n', ...
        p.delta*1e3, beta, p.l/beta, p.delta^2/p.D);
    fprintf('   t = tau: cF = %.4f (kvázistac. %.4f), max. eltérés %.4f\n', ...
        interp1(t, cF, p.l/beta), interp1(t, cq, p.l/beta), max(abs(cF - cq)));
    subplot(1, 2, i); plot(t, cF, 'b', t, cq, 'r--', 'LineWidth', 1.6); grid on
    xlabel('t [s]'); ylabel('c_F [mol/l]'); title(sprintf('\\delta = %.1f mm', p.delta*1e3))
    legend('dinamikus filmmodell', 'kvázistacionárius', 'Location', 'southeast')
end
% <<pelda1_vege>>
abra_mentes(f1, 'ch14_film', [16 7]);

%% 14.2. példa – az anyagátadási tényező a három elmélet szerint
% <<pelda2>>
D = 1.9e-9;  delta = 2e-5;  tcs = 0.1;  s = 10;   % m2/s (CO2 vízben), m, s, 1/s
kfilm = D/delta;  kpen = 2*sqrt(D/(pi*tcs));  kdan = sqrt(D*s);
fprintf('film (delta = %g µm): k_L = %.2e m/s\npenetráció (t* = %.1f s): k_L = %.2e m/s\nDanckwerts (s = %g 1/s): k_L = %.2e m/s\n', ...
    delta*1e6, kfilm, tcs, kpen, s, kdan);
D2 = 2.4e-9;                                       % O2 vízben
fprintf('O2/CO2 arány: film %.3f, penetráció és Danckwerts %.3f\n', D2/D, sqrt(D2/D));
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
tt = linspace(0.001, tcs, 400);
plot(tt, sqrt(D./(pi*tt))*1e3, 'b', 'LineWidth', 1.5); hold on
plot([0 tcs], kpen*[1 1]*1e3, 'r--', [0 tcs], kfilm*[1 1]*1e3, 'k:', 'LineWidth', 1.3); grid on
xlabel('t [s] (a felületelem kora)'); ylabel('j/c^* [mm/s]'); ylim([0 0.6])
legend('pillanatnyi (penetráció)', 'átlag t^*-ig', 'filmelmélet', 'Location', 'northeast')
abra_mentes(f2, 'ch14_penetracio', [10 7]);

%% 14.3. példa – kétfilm-elmélet: melyik fázis a meghatározó?
% <<pelda3>>
kL = 1e-4;  kG = 1e-2;                             % m/s
gazok = {'O2', 30;  'SO2', 0.025;  'NH3', 1e-3};   % m = cG/cL egyensúlyban (dimenziótlan)
for i = 1:size(gazok, 1)
    m = gazok{i, 2};
    RL = 1/kL;  RG = 1/(m*kG);  KL = 1/(RL + RG);
    fprintf('%-4s m = %-6g: K_L = %.3e m/s, a folyadékoldali ellenállás aránya %.1f %%\n', ...
        gazok{i, 1}, m, KL, 100*RL/(RL + RG));
end
% <<pelda3_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 14.1. feladat – filmvastagság a mért anyagátadási tényezőből
for kLm = [1e-5 1e-4 4e-4]
    fprintf('14.1: k_L = %.0e m/s -> delta = %.1f µm\n', kLm, 1.9e-9/kLm*1e6);
end
% 14.2. feladat – érintkezési idő a penetrációs elméletből
fprintf('14.2: k_L = 1e-4 m/s -> t* = 4D/(pi k_L^2) = %.3f s\n', 4*1.9e-9/(pi*1e-8));
% 14.3. feladat – 90 %-os telítés ideje a kvázistacionárius modellben
fprintf('14.3: t90 = (l/beta) ln 10 = %.0f s (delta = 0,1 mm), %.0f s (0,5 mm)\n', ...
    5e-3/(2e-9/1e-4)*log(10), 5e-3/(2e-9/5e-4)*log(10));
% 14.4. feladat – felületmegújulási sebesség és az átlagos felületi életkor
s4 = (1e-4)^2/1.9e-9;
fprintf('14.4: s = k_L^2/D = %.2f 1/s, átlagos életkor 1/s = %.3f s\n', s4, 1/s4);
% 14.5. feladat – az áram SO2-re (cG = 0,1 mol/m3, cL = 0)
m = 0.025;  KL = 1/(1/kL + 1/(m*kG));  j = KL*(0.1/m - 0);
cLi = (kG*0.1 + kL*0)/(kL + m*kG);                 % a határfelületi folyadékkoncentráció
fprintf('14.5: j = %.3e mol/(m2 s), c_L,i = %.3f mol/m3, c_G,i = %.4f mol/m3\n', j, cLi, m*cLi);
