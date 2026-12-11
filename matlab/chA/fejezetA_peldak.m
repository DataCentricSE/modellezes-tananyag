%% A függelék – A priori és a posteriori modell: kemosztát-projekt
% Futtatás a matlab/chA mappából:  >> fejezetA_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% A.1. lépés – „mérési adatok” az a priori modellből
% <<adatok>>
th0 = [0.5 0.2 0.5];  Sbe = 10;                 % mu_max [1/h], Ks [g/l], Y [g/g]; g/l
D = (0.05:0.05:0.40).';
eX = [0.04 -0.06 0.03 0.05 -0.04 0.02 -0.03 0.06].';      % rögzített mérési hibák (reprodukálhatóság)
eS = [0.05 -0.04 0.06 -0.03 0.04 -0.05 0.07 -0.06].';     % relatív hiba a szubsztrátmérésben
[X0, S0] = monod_stac(D, th0, Sbe);
Xm = X0 + eX;  Sm = S0.*(1 + eS);
fprintf('  D [1/h]   X [g/l]   S [g/l]\n');  fprintf('%8.2f %9.3f %9.4f\n', [D Xm Sm].');
% <<adatok_vege>>

%% A.2. lépés – a posteriori (fekete doboz) modell: polinom
% <<aposteriori>>
pX = polyfit(D, Xm, 2);  pP = polyfit(D, D.*Xm, 3);
fprintf('X(D) = %.3f D^2 %+.3f D %+.3f;  maradék szórás %.3f g/l\n', pX, std(Xm - polyval(pX, D)));
% <<aposteriori_vege>>

%% A.3. lépés – a priori (fehér doboz) modell paraméterbecslése
% <<apriori>>
J = @(lth) monod_hiba(lth, D, Xm, Sm, Sbe);
c = polyfit(1./Sm, 1./D, 1);                     % kezdőbecslés: 1/D = 1/mu_max + (Ks/mu_max) (1/S)
th_lin = [1/c(2), c(1)/c(2), mean(Xm./(Sbe - Sm))];
fprintf('linearizált becslés: mu_max = %.4f 1/h, Ks = %.4f g/l, Y = %.4f\n', th_lin);
lth = fminsearch(J, log(th_lin), optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxFunEvals', 2e4, 'MaxIter', 2e4));
th = exp(lth);
fprintf('becsült paraméterek: mu_max = %.4f 1/h, Ks = %.4f g/l, Y = %.4f\n', th);
fprintf('(valódi értékek:     %.1f, %.1f, %.1f)\n', th0);
% <<apriori_vege>>

%% A.4. lépés – előrejelzés a mérési tartományon kívül
% <<elorejelzes>>
Dk = [0.30 0.45 0.48 0.50];
Xa = monod_stac(Dk, th, Sbe);  Xp = polyval(pX, Dk);  Xv = monod_stac(Dk, th0, Sbe);
fprintf('   D    valódi X   a priori   polinom\n');  fprintf('%5.2f %9.3f %10.3f %9.3f\n', [Dk; Xv; Xa; Xp]);
Dc = th(1)*Sbe/(th(2) + Sbe);
Dopt = th(1)*(1 - sqrt(th(2)/(th(2) + Sbe)));    % a termelékenység D*X maximuma
fprintf('a priori: kimosódás D_c = %.3f 1/h, optimum D = %.3f 1/h, D*X = %.3f g/(l h)\n', Dc, Dopt, ...
    Dopt*monod_stac(Dopt, th, Sbe));
Dv = th0(1)*(1 - sqrt(th0(2)/(th0(2) + Sbe)));
fprintf('valódi:   kimosódás D_c = %.3f 1/h, optimum D = %.3f 1/h, D*X = %.3f g/(l h)\n', ...
    th0(1)*Sbe/(th0(2) + Sbe), Dv, Dv*monod_stac(Dv, th0, Sbe));
Dpd = fminbnd(@(d) -polyval(pP, d), 0.05, 0.6);
fprintf('polinom:  optimum D = %.3f 1/h, D*X = %.3f g/(l h)\n', Dpd, polyval(pP, Dpd));
% <<elorejelzes_vege>>
f1 = figure('Visible', 'off');
Ds = linspace(0, 0.55, 300);
plot(Ds, monod_stac(Ds, th0, Sbe), 'k', Ds, monod_stac(Ds, th, Sbe), 'b--', Ds, polyval(pX, Ds), 'r-.', 'LineWidth', 1.5)
hold on; plot(D, Xm, 'ko', 'MarkerFaceColor', 'w'); grid on; ylim([-1 6])
xline_x = [min(D) max(D)];  yl = ylim;
plot([xline_x; xline_x], [yl; yl].', 'k:')
xlabel('D [1/h]'); ylabel('X [g/l]')
legend('valódi rendszer', 'a priori (illesztett Monod)', 'a posteriori (polinom)', 'mérések', 'Location', 'southwest')
abra_mentes(f1, 'chA_projekt', [11 7.5]);
