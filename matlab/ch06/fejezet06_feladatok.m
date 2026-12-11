%% 6. fejezet – Feladatok (MATLAB/Octave)
% A feladatok szövege és megoldása a könyv 6.8. szakaszában található.
% Töltse ki a TODO helyeket! Ellenőrzés: a fejezet06_peldak.m utolsó blokkja.
clear; clc
p = struct('D', 1.5e-9, 'k', 100, 'c0', 0.1);   % m2/s, m3/(kmol s), kmol/m3

%% 6.1. feladat – a reakciózóna vastagsága
% TODO: ell = sqrt(6*p.D/(p.k*p.c0)); (1 + x/ell)^-2 = 0,1

%% 6.2. feladat – mikor stacionárius a rendszer?
% TODO: t95 = 5/(6*k*c0)*log(20); numerikusan diffreak_explicit-tel, |j/j_st - 1| < 0,01

%% 6.3. feladat – az explicit séma stabilitási határa
% TODO: dtkrit = dx^2/(2*D + k*c0*dx^2); futtatás 0,99*dtkrit és 1,01*dtkrit lépésközzel

%% 6.4. feladat – hasonlósági átszámítás
% TODO: t_c = 1/(k c0), L_c = sqrt(D/(k c0)), j_st ~ c0^(3/2)

%% 6.5. feladat – hővezetési analógia
a = 1.4e-7;  lam = 0.6;                          % m2/s, W/(m K)
% TODO: T = 20 + 60*erfc(1e-3/(2*sqrt(a*10))); q = lam*60/sqrt(pi*a*10); sqrt(a/p.D)
