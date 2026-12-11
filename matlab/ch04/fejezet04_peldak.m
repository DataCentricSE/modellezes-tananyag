%% 4. fejezet – Bioreaktorok: linearizálás és stabilitás
% A könyv 4.1–4.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch04 mappából:
%   >> fejezet04_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);

%% 4.1. példa – kemosztát Monod-kinetikával: dinamikus szimuláció
% <<pelda1>>
mumax = 0.53;  km = 0.12;  kI = 0.4545;                 % 1/h, g/l, l/g
monod = @(S) mumax*S./(km + S);
inhib = @(S) mumax*S./(km + S + kI*S.^2);
p = struct('mu', monod, 'D', 0.3, 'Sbe', 4, 'Y', 0.4);   % 1/h, g/l, -
[t, Y] = ode45(@(t,y) kemosztat(t, y, p), 0:0.1:40, [0.1; 4], opts);
fprintf('t = 40 h:  X = %.4f g/l,  S = %.4f g/l\n', Y(end,1), Y(end,2));
fprintf('X max. változása az utolsó 5 h-ban: %.1e g/l\n', max(abs(diff(Y(end-50:end,1)))));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); Sg = linspace(0, 4, 400);
plot(Sg, monod(Sg), Sg, inhib(Sg), 'LineWidth', 1.6); hold on; plot([0 4], [0.3 0.3], 'k--')
grid on; xlabel('S [g/l]'); ylabel('\mu [1/h]'); legend('Monod', 'inhibíciós', 'D = 0,3 1/h', 'Location', 'east')
subplot(1,2,2); plot(t, Y, 'LineWidth', 1.6); grid on
xlabel('t [h]'); ylabel('c [g/l]'); legend('X', 'S', 'Location', 'east')
abra_mentes(f1, 'ch04_monod', [16 7]);

%% 4.2. példa – stacionárius állapotok és stabilitásuk
% <<pelda2>>
for kin = {monod, inhib}
    p.mu = kin{1};
    [Xs, Ss] = stac_kemosztat(p);
    for i = 1:numel(Xs)
        A = jacobi_numerikus(@(y) kemosztat(0, y, p), [Xs(i); Ss(i)]);
        lam = eig(A);
        if all(real(lam) < 0), st = 'stabil'; else, st = 'instabil'; end
        fprintf('X = %.4f, S = %.4f g/l:  sajátértékek %s  -> %s\n', ...
            Xs(i), Ss(i), mat2str(lam.', 4), st);
    end
    fprintf('\n');
end
% <<pelda2_vege>>

%% 4.3. példa – a linearizált állapottér-modell (Monod, munkapont)
% <<pelda3>>
p.mu = monod;
[Xs, Ss] = stac_kemosztat(p);  ys = [Xs(2); Ss(2)];
A = jacobi_numerikus(@(y) kemosztat(0, y, p), ys);
dmu = (monod(ys(2) + 1e-7) - monod(ys(2) - 1e-7))/2e-7;    % dmu/dS
Aan = [monod(ys(2)) - p.D,  ys(1)*dmu;
       -monod(ys(2))/p.Y,   -p.D - ys(1)*dmu/p.Y];          % analitikus Jacobi-mátrix
B = [-ys(1), 0; p.Sbe - ys(2), p.D];                        % u = [D - Ds; Sbe - Sbe,s]
fprintf('A = %s\n|A - A_analitikus| = %.1e\nB = %s\n', mat2str(A, 4), norm(A - Aan), mat2str(B, 4));
du = [0; 0.4];                                              % Sbe: 4 -> 4,4 g/l
dxs = -A\(B*du);
p2 = p;  p2.Sbe = 4.4;  [Xs2, Ss2] = stac_kemosztat(p2);
fprintf('Sbe = 4,4 g/l: lineáris modell X = %.4f, S = %.4f\n              nemlineáris   X = %.4f, S = %.4f\n', ...
    ys(1) + dxs(1), ys(2) + dxs(2), Xs2(2), Ss2(2));
% <<pelda3_vege>>

%% 4.2. példa (folytatás) – inhibíciós kinetika: bistabilitás a fázissíkon
p.mu = inhib;
[Xs, Ss] = stac_kemosztat(p);
f3 = figure('Visible', 'off'); hold on
kezd = [0.1 4; 0.4 3.5; 1.0 3.0; 1.4 2.0; 0.3 0.5; 1.2 0.1; 0.8 2.5; 1.6 0.6; 0.6 1.6; 1.0 1.0];
for i = 1:size(kezd, 1)
    [~, Yf] = ode45(@(t,y) kemosztat(t, y, p), [0 100], kezd(i,:)', opts);
    if Yf(end,1) > 0.5, st = 'b-'; else, st = 'r-'; end
    plot(Yf(:,1), Yf(:,2), st, 'LineWidth', 1); plot(kezd(i,1), kezd(i,2), 'ko', 'MarkerSize', 3)
end
plot(Xs, Ss, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 6)
grid on; xlabel('X [g/l]'); ylabel('S [g/l]'); xlim([0 1.8]); ylim([0 4.2])
abra_mentes(f3, 'ch04_bistabil', [12 9]);

%% 4.4. példa – ragadozó–zsákmány rendszer
% <<pelda4>>
q = struct('D', 0.15, 'mu1max', 0.8, 'KS', 5, 'Sbe', 30, 'YS', 2, 'YX', 1.5, 'KX', 5);
for m2 = [0.25 0.35 0.40]
    q.mu2max = m2;
    ys = stac_ragadozo(q);
    lam = eig(jacobi_numerikus(@(y) ragadozo_zsakmany(0, y, q), ys));
    fprintf('mu2max = %.2f: S = %.3f, x1 = %.3f, x2 = %.3f\n   sajátértékek %s\n', ...
        m2, ys, mat2str(lam.', 4));
end
% <<pelda4_vege>>
f4 = figure('Visible', 'off');
m2v = [0.25 0.35 0.40];
for k = 1:3
    q.mu2max = m2v(k);
    [t4, Y4] = ode45(@(t,y) ragadozo_zsakmany(t, y, q), [0 500], [30; 1; 1], opts);
    subplot(2,3,k); plot(t4, Y4(:,2:3), 'LineWidth', 1.2); grid on
    title(sprintf('\\mu_{2,max} = %.2f', m2v(k))); xlabel('t [h]');
    if k == 1, ylabel('x_1, x_2 [g/l]'); legend('x_1', 'x_2'); end
    subplot(2,3,k+3); plot(Y4(:,2), Y4(:,3), 'LineWidth', 1); grid on
    xlabel('x_1 [g/l]'); if k == 1, ylabel('x_2 [g/l]'); end
end
abra_mentes(f4, 'ch04_ragadozo', [16 10]);

%% A feladatok ellenőrző számításai
% 4.1. feladat – kimosódás és maximális termelékenység (Monod)
Dkrit = mumax*p.Sbe/(km + p.Sbe);
Pfun = @(D) -D.*p.Y.*(p.Sbe - km*D./(mumax - D));           % -D*X, X = Y (Sbe - S(D))
[Dopt, Pmin] = fminbnd(Pfun, 0.01, Dkrit - 1e-6, optimset('TolX', 1e-10));
fprintf('\n4.1: Dkrit = %.4f 1/h;  Dopt = %.4f 1/h,  max. termelékenység = %.4f g/(l h), X = %.4f g/l\n', ...
    Dkrit, Dopt, -Pmin, -Pmin/Dopt);
% 4.2. feladat – a lineáris modell érvényessége: a hígítási sebesség változása
p.mu = monod;  p.D = 0.3;  [Xs0, Ss0] = stac_kemosztat(p);  y0 = [Xs0(2); Ss0(2)];
A0 = jacobi_numerikus(@(y) kemosztat(0, y, p), y0);
B0 = [-y0(1), 0; p.Sbe - y0(2), p.D];
for dD = [0.03 0.15]
    dx = -A0\(B0*[dD; 0]);
    p2 = p;  p2.D = 0.3 + dD;  [Xs2, Ss2] = stac_kemosztat(p2);
    fprintf('4.2: D = %.2f 1/h: lineáris X = %.4f, S = %.4f;  nemlineáris X = %.4f, S = %.4f g/l\n', ...
        p2.D, y0(1) + dx(1), y0(2) + dx(2), Xs2(2), Ss2(2));
end
% 4.3. feladat – a bistabilitás tartománya (inhibíciós kinetika)
Sopt = sqrt(km/kI);
fprintf('4.3: mu(Sbe) = %.4f 1/h,  mu_max,eff = %.4f 1/h (S = %.4f g/l)\n', inhib(4), inhib(Sopt), Sopt);
% 4.4. feladat – lengésidő és csillapodás (mu2max = 0,35)
q.mu2max = 0.35;  lam = eig(jacobi_numerikus(@(y) ragadozo_zsakmany(0, y, q), stac_ragadozo(q)));
lc = lam(abs(imag(lam)) > 1e-9);  lc = lc(1);
fprintf('4.4: periódus = %.2f h, csillapodási időállandó = %.2f h\n', 2*pi/abs(imag(lc)), -1/real(lc));
% 4.5. feladat – a Hopf-bifurkáció helye
mr = @(m2) max(real(eig(jacobi_numerikus(@(y) ragadozo_zsakmany(0, y, setfield(q, 'mu2max', m2)), ...
    stac_ragadozo(setfield(q, 'mu2max', m2))))));
m2H = fzero(mr, [0.36 0.40]);
fprintf('4.5: Hopf-pont: mu2max = %.4f 1/h\n', m2H);
