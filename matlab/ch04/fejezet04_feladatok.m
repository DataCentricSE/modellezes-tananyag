%% 4. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 4.6. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet04_peldak.m utolsó blokkja.
clear; clc
mumax = 0.53;  km = 0.12;  kI = 0.4545;  Sbe = 4;  Y = 0.4;
monod = @(S) mumax*S./(km + S);
inhib = @(S) mumax*S./(km + S + kI*S.^2);

%% 4.1. feladat – kimosódás és maximális termelékenység
% TODO: Dkrit = monod(Sbe); fminbnd a -D*Y*(Sbe - km*D/(mumax - D)) függvényre

%% 4.2. feladat – a lineáris modell érvényessége
% TODO: p = struct('mu', monod, 'D', 0.3, 'Sbe', 4, 'Y', 0.4); stac_kemosztat, jacobi_numerikus;
%       dx = -A\(B*[dD; 0]) és a nemlineáris stacionárius állapot D = 0,33 és 0,45 mellett

%% 4.3. feladat – a bistabilitás tartománya
% TODO: inhib(Sbe) és inhib(sqrt(km/kI))

%% 4.4–4.5. feladat – ragadozó–zsákmány rendszer
q = struct('D', 0.15, 'mu1max', 0.8, 'KS', 5, 'Sbe', 30, 'YS', 2, 'YX', 1.5, 'KX', 5);
% TODO: q.mu2max = 0.35; stac_ragadozo, jacobi_numerikus, eig; Hopf-pont fzero-val
