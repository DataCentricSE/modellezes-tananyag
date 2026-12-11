%% 20. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 20.7. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet20_peldak.m utolsó blokkja.
clear; clc
k = pmma_kinetika(343.15);

%% 20.1. feladat – az AIBN felezési ideje
% TODO: log(2)/k.d 60 és 70 °C-on

%% 20.2–20.3. feladat – kinetikus lánchossz és Mayo-egyenlet
% TODO: nu = kp M/sqrt(2 f kd I ktd); 1/DPn = 1/nu + CM + CS S/M

%% 20.4. feladat – adiabatikus hőmérséklet-emelkedés
% TODO: 57800*4/1800

%% 20.5. feladat – kétszeres iniciátor
% TODO: ode45(@(t, y) pmma_rhs(t, y, k), ..., [0.04; 4; 6; 0; 0; 0])
