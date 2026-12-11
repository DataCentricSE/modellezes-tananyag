%% 10. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 10.5. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet10_peldak.m utolsó blokkja.
clear; clc

%% 10.1. feladat – telítésig tartó oldódás
% TODO: p.cs = 300; ode45(@(t, r) oldodas(t, r, p), ...)

%% 10.2–10.3. feladat – kifogyó mag modell
% TODO: tau a fele akkora sugárral; fzero(@(x) magmodell(x, tau)*[0;0;0;1] - 1000, [0.01 0.999])

%% 10.4–10.5. feladat – hatásossági tényező
% TODO: fzero(@(f) hatasossag(f, 'gomb') - 0.9, [0.1 5]); hatasossag(1, 'lap'), hatasossag(3, 'gomb')
