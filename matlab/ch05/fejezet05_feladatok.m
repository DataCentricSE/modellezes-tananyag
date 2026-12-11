%% 5. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 5.5. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet05_peldak.m utolsó blokkja.
clear; clc
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

%% 5.1. feladat – a 2-ciklus (alfa = 3,2)
% TODO: n12 = ((alfa+1) + [-1 1]*sqrt((alfa+1)*(alfa-3)))/(2*alfa); stabilitás: g'(n1)*g'(n2)

%% 5.2. feladat – Ljapunov-exponens
% TODO: n = logisztikus(alfa, 0.2, 100500); mean(log(abs(alfa*(1 - 2*n(501:end-1)))))

%% 5.3. feladat – a Lorenz-modell Hopf-pontja
sigma = 10;  b = 8/3;
% TODO: fzero a max(real(eig(lorenz_jacobi(xs(r), sigma, r, b)))) függvényre a [20 30] intervallumon

%% 5.4. feladat – a Lorenz-attraktor Ljapunov-exponense (Benettin-módszer)
% TODO: két pálya ode45-tel, 1 időegységenként d0 = 1e-8 távolságra visszaállítva, 200 időegység

%% 5.5. feladat – a logisztikus differenciálegyenlet explicit Euler-megoldása
% TODO: n(k+1) = n(k) + h*n(k)*(1 - n(k)), h = 0,5; 1,5; 2,2; 2,7
