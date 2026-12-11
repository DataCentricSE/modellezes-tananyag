%% 1. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 1.9. szakaszában található.
% Töltse ki a TODO helyeket! Az eredményeket a könyv Eredmény lépésével,
% ill. a fejezet01_peldak.m szkript utolsó blokkjának kimenetével vetheti össze.
clear; clc

%% 1.1. feladat – modellek besorolása
% TODO: szöveges válasz (táblázat a 9 szempont szerint)

%% 1.2. feladat – a tartályok ugrásválasza
p = struct('A1', 2, 'A2', 1, 'R1', 50, 'R2', 150);  q = 0.01;
% TODO: [A, B] = ket_tartaly(p); stacionárius szintek: -A\B*q;
% TODO: ode45 + fzero a 95%-os szinthez tartozó időkre

%% 1.3. feladat – recirkuláció r = 0,95 visszanyeréssel
pr = struct('F0', 100, 'X', 0.25, 'r', 0.95);
% TODO: g = @(R) recirkulacio(R, pr); direkt_iteracio és wegstein; teljes konverzió

%% 1.4. feladat – az oregonátor periódusideje
% TODO: ode23s (RelTol = AbsTol = 1e-6) a [0 1000] intervallumon, csúcsok y1 > 1e4

%% 1.5. feladat – másodrendű bemenet–kimenet modell Kalman-alakban
z = 0.3;  w0 = 0.5;  K = 2;
% TODO: A5 = [0 1; -w0^2 -2*z*w0]; B5 = [0; K*w0^2]; eig, ode45, csúcs keresése
