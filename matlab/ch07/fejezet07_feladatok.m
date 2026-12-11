%% 7. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 7.7. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet07_peldak.m utolsó blokkja.
clear; clc
tm_ = [0 0.5 1 1.5 2 2.5 3 3.5 4 5 6 7 8 10 12].';                    % h
cm_ = [0 0.32 0.92 1.2 1.42 1.3 1.15 0.9 0.75 0.4 0.25 0.09 0.05 0.01 0].';  % kmol/m3

%% 7.1. feladat – holttér
% TODO: aktív térfogat = B*t_átl, holttér = V - aktív térfogat

%% 7.2. feladat – dugóáram + TKE a momentumok módszerével
% TODO: R = rtd_fuggvenyek(tm_, cm_); t_m = sqrt(R.s2); t_p = R.tm - t_m; kombinalt_E

%% 7.3. feladat – axiális diszperziós modell
% TODO: fzero(@(Pe) 2/Pe - 2/Pe^2*(1 - exp(-Pe)) - R.s2/R.tm^2, [0.5 50])

%% 7.4. feladat – szegregált áramlás
% TODO: trapz(t, cbe./(1 + k*cbe*t).*E)

%% 7.5. feladat – tartályszám tervezése
% TODO: stacionárius kaszkád tau_i = 3/N tartályonként
