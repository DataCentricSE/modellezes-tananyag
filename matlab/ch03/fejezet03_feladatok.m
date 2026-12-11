%% 3. fejezet – Feladatok: részletes és redukált modellek (MATLAB/Octave)
% A feladatok a könyv 3.8. szakaszában találhatók, megoldással együtt.
% Töltse ki a TODO jelölésű helyeket! Az eredményeket a könyv Eredmény
% lépésével, ill. a fejezet03_peldak.m szkript utolsó blokkjának kimenetével
% vetheti össze. A szükséges függvények ebben a mappában vannak.
clear; clc
c0 = [1; 0; 0];

%% 3.1. feladat – zárt alakú megoldás (k1 = k2 = 0,01; k3 = 0,02 1/s; t = 100 s)
k = [0.01 0.01 0.02];
% TODO: sajátértékek a (3.7) képlettel, cB, cC, cD a (3.8) képlettel
% TODO: ellenőrzés: expm(rendszermatrix(k)*100)*c0

%% 3.2. feladat – stabil lépésköz (k1 = k2 = 1; k3 = 0,01 1/s)
k = [1 1 0.01];
% TODO: eig(rendszermatrix(k)), dt_max = 2/max|lambda|
% TODO: keff = k2*k3/(k1+k2) és a hozzá tartozó dt_max

%% 3.3. feladat – látszólagos sebességi állandó (k = [0,04 0,05 0,0005] 1/s)
k = [0.04 0.05 0.0005];
% TODO: keff, felezési idő, cD(1000 s) a részletes modellel és rm2_lassu-val, relatív hiba

%% 3.4. feladat – konverziós idő Michaelis–Menten-kinetikával
p = struct('k1',100,'k2',20,'k3',10,'cE0',0.02,'cS0',1);
% TODO: KM, vmax, t90 a (3.31) képlettel
% TODO: részletes modell ode23s-sel (enzim_reszletes), t90 interp1 + fzero segítségével

%% 3.5. feladat – a kvázistacionárius közelítés érvényessége (cE0 = 0,02 és 0,5 mol/l)
% TODO
