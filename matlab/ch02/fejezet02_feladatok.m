%% 2. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 2.9. szakaszában található.
% Töltse ki a TODO helyeket! Az eredményeket a könyv Eredmény lépésével,
% ill. a fejezet02_peldak.m szkript utolsó blokkjának kimenetével vetheti össze.
clear; clc

%% 2.1. feladat – lassabban telő tartály
p = struct('qbe', 0.010, 'qki', 0.008, 'cbe', 50);  V0 = 2;  Vmax = 5;
% TODO: megtelési idő; ode45 a keverotartaly függvénnyel; c a megteléskor

%% 2.2. feladat – hány tartály kell?
Da = 2;
% TODO: X_N = 1 - (1 + Da./N).^(-N); find(X_N >= 0.98*(1 - exp(-Da)), 1)

%% 2.3. feladat – axiális diszperzió, Pe = 2, Da = 1
% TODO: [z, c] = axialis_diszperzio(2, 1, 400); X = 1 - c(end); wehner_wilhelm(2, 1)

%% 2.4. feladat – fűtőteljesítmény 40 °C-hoz
rho = 1000;  cp = 4180;  V = 2;  q = 0.002;  Tbe = 15;  Tk = 15;  UA = 800;
% TODO: Q a stacionárius energiamérlegből

%% 2.5. feladat – gázáramlás fűtött csőben
T1 = 300;  T2 = 600;  v1 = 5;
% TODO: v2 = v1*T2/T1
