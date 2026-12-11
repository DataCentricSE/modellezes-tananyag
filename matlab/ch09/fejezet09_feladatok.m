%% 9. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 9.6. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet09_peldak.m utolsó blokkja.
clear; clc
rng(2026);  N = 1000;

%% 9.1. feladat – szükséges mintaszám
% TODO: p = pi/4; Nszuks = (1.96*4*sqrt(p*(1-p))/0.0005)^2

%% 9.2. feladat – események száma a kevertséghez
% TODO: g = 2*log(0.01)/log(1 - a/(N-1)), a = 1 és 2/3

%% 9.3. feladat – a kezdeti eloszlás hatása
% TODO: c = zeros(N,1); c(1:M) = 100/M; jelzoanyag_mc(c, 10000, 'veletlen', 10000)

%% 9.4. feladat – Halton-pontok
% TODO: halton(5, [2 3])

%% 9.5. feladat – a termék eltérő átadódása
% TODO: p = struct('N', 1000, 'nu', 2, 'dt', 0.01, 'tmax', 5, 'omegaC', 0.2); reakcio_mc(p)
