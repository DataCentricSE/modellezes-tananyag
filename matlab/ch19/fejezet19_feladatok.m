%% 19. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 19.6. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet19_peldak.m utolsó blokkja.
clear; clc
addpath(fullfile('..', 'ch10'));
p = haromfazis_parameterek();

%% 19.1. feladat – szemcseméret és hatásosság
% TODO: phi = R sqrt(kv/De); hatasossag(phi, 'gomb'); 3/phi

%% 19.2. feladat – félmaximális sebesség
% TODO: cA = 1/K

%% 19.3–19.5. feladat – a csörgedező ágy változatai
% TODO: p.R = 0.5e-3; p.bLaL = 0.1; ode45(@(z, y) csorgedezo_agy(z, y, p), ...)
