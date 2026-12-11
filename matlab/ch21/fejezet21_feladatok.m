%% 21. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 21.6. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet21_peldak.m utolsó blokkja.
clear; clc
F0 = 36500*[0.10 0.08 0.80 0.004 0.016];
W = 7900*pi*0.04^2/4*12*1775*0.6;

%% 21.1. feladat – adszorpciós paraméterek
% TODO: log(3453.38), log(1.578e-3), log(6.62e-16)

%% 21.2. feladat – hőterhelés
% TODO: [~, F] = metanol_futtat(F0, 523.15, 150e5, W); xi1, xi2, Q = xi1*dH1 + xi2*dH2

%% 21.3. feladat – a vízgáz-reakció egyensúlya
% TODO: K2 = 122 exp(-11398.24/T)/(1.1412 exp(-6624.98/T))

%% 21.4–21.5. feladat – más reaktorméret és CO-tartalom
% TODO: metanol_futtat az új W-vel, illetve módosított F0(1)-gyel
