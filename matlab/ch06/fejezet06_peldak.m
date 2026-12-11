%% 6. fejezet – Instacionárius diffúzió és reakció: közelítő megoldások, hasonlóság, analógia
% A könyv 6.1–6.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch06 mappából:
%   >> fejezet06_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 6.1. példa – a határesetek analitikus megoldása
% <<pelda1>>
p = struct('D', 1.5e-9, 'k', 100, 'c0', 0.1);   % m2/s, m3/(kmol s), kmol/m3
ell = sqrt(6*p.D/(p.k*p.c0));                     % a stacionárius profil hosszléptéke, m
cst = @(x) p.c0./(1 + x/ell).^2;                  % stacionárius profil
jst = sqrt(2/3*p.D*p.k*p.c0^3);                   % stacionárius fluxus, kmol/(m2 s)
cfiz = @(x, t) p.c0*erfc(x./(2*sqrt(p.D*t)));     % reakciómentes (fizikai) diffúzió
jfiz = @(t) p.c0*sqrt(p.D./(pi*t));
fprintf('l = %.3e m;  j_st = %.4e kmol/(m2 s);  c(l)/c0 = %.3f\n', ell, jst, cst(ell)/p.c0);
fprintf('reakció nélkül: j(0,1 s) = %.4e, j(1 s) = %.4e kmol/(m2 s)\n', jfiz(0.1), jfiz(1));
fprintf('a két fluxus t = %.4f s-nál egyenlő\n', p.D*p.c0^2/(pi*jst^2));
% <<pelda1_vege>>

%% 6.2. példa – numerikus megoldás: explicit és szemiimplicit séma
% <<pelda2>>
L = 3e-4;  N = 300;  dx = L/N;                  % m
dtkrit = dx^2/(2*p.D + p.k*p.c0*dx^2);            % az explicit séma stabilitási határa
tment = [0.01 0.03 0.1 0.3 1];
[x, cE, tk, jE] = diffreak_explicit(p, L, N, 0.4*dtkrit, 1, tment);
fprintf('dx = %.1e m, dt_krit = %.4e s;  explicit (dt = 0,4 dt_krit): j(1 s) = %.4e\n', dx, dtkrit, jE(end));
for f = [1 10 50]
    [~, cS, jS] = diffreak_szemiimplicit(p, L, N, f*0.4*dtkrit, 1);
    fprintf('szemiimplicit, dt = %2d x 0,4 dt_krit: j(1 s) = %.4e  (eltérés %5.2f %%)\n', ...
        f, jS, 100*(jS - jE(end))/jE(end));
end
[~, ~, ~, jI] = diffreak_explicit(p, L, N, 1.05*dtkrit, 0.2, []);
fprintf('explicit, dt = 1,05 dt_krit: max |j| a 0,2 s alatt = %.1e  -> instabil\n', max(abs(jI)));
N2 = 600;  dx2 = L/N2;  dt2 = 0.4*dx2^2/(2*p.D + p.k*p.c0*dx2^2);   % rácsfinomítás
[x, cE, tk, jE] = diffreak_explicit(p, L, N2, dt2, 1, tment);
fprintf('explicit, dx = %.1e m: j(1 s) = %.4e kmol/(m2 s)\n', dx2, jE(end));
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); plot(x*1e6, cE, 'LineWidth', 1.4); hold on
plot(x*1e6, cst(x), 'k--', 'LineWidth', 1.2); grid on
xlabel('x [\mum]'); ylabel('c_A [kmol/m^3]'); xlim([0 120])
legend([arrayfun(@(t) sprintf('t = %g s', t), tment, 'UniformOutput', false), {'stacionárius'}])
subplot(1,2,2); loglog(tk(2:end), jE(2:end), 'b', 'LineWidth', 1.6); hold on
loglog(tk(2:end), jfiz(tk(2:end)), 'r--', [1e-3 1], [jst jst], 'k--', 'LineWidth', 1.2); grid on
xlabel('t [s]'); ylabel('j [kmol/(m^2 s)]'); xlim([1e-3 1])
legend('numerikus', 'reakció nélkül', 'stacionárius', 'Location', 'southwest')
abra_mentes(f1, 'ch06_numerikus', [16 7]);

%% 6.3. példa – közelítő megoldás integrálmódszerrel (két profilfüggvény)
% <<pelda3>>
kc = p.k*p.c0;
a_par = @(t) sqrt(10*p.D/kc*(1 - exp(-6*kc*t/5)));     % c = c0 (1 - x/a)^2, 0 <= x <= a
j_par = @(t) 2*p.D*p.c0./a_par(t);
b_exp = @(t) sqrt(kc/(2*p.D)./(1 - exp(-kc*t)));       % c = c0 exp(-b x)
j_exp = @(t) p.D*p.c0*b_exp(t);
for t = [0.02 0.1 1]
    jn = interp1(tk, jE, min(t, tk(end)));
    fprintf('t = %4.2f s: num. %.3e;  parab. %.3e (%+5.1f %%);  exp. %.3e (%+5.1f %%)\n', ...
        t, jn, j_par(t), 100*(j_par(t)/jn - 1), j_exp(t), 100*(j_exp(t)/jn - 1));
end
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
subplot(1,2,1); tt = logspace(-3, 0, 200);
loglog(tk(2:end), jE(2:end), 'b', tt, j_par(tt), 'r--', tt, j_exp(tt), 'g-.', 'LineWidth', 1.4); grid on
xlabel('t [s]'); ylabel('j [kmol/(m^2 s)]'); xlim([1e-3 1])
legend('numerikus', 'parabolikus profil', 'exponenciális profil', 'Location', 'southwest')
subplot(1,2,2); hold on
for m = [1 3 5]
    t = tment(m);
    plot(x*1e6, cE(:, m), 'b', 'LineWidth', 1.4)
    plot(x*1e6, p.c0*max(0, 1 - x/a_par(t)).^2, 'r--', x*1e6, p.c0*exp(-b_exp(t)*x), 'g-.', 'LineWidth', 1.2)
end
grid on; box on; xlabel('x [\mum]'); ylabel('c_A [kmol/m^3]'); xlim([0 100])
legend('numerikus', 'parabolikus', 'exponenciális')
abra_mentes(f2, 'ch06_integral', [16 7]);

%% 6.4. példa – hasonlóság: dimenziótlan alak
% <<pelda4>>
Z = {};  C = {};
q = struct('D', 6e-9, 'k', 50, 'c0', 0.4);       % második anyagrendszer
for s = {p, q}
    s = s{1};  Lc = sqrt(s.D/(s.k*s.c0));  tc = 1/(s.k*s.c0);  jc = s.D*s.c0/Lc;
    dxs = 30*Lc/300;  dts = 0.4*dxs^2/(2*s.D + s.k*s.c0*dxs^2);
    [xs, cs, tks, js] = diffreak_explicit(s, 30*Lc, 300, dts, 3*tc, [0.3 3]*tc);
    fprintf('L_c = %.3e m, t_c = %.3f s:\n   j(t_c)/j_c = %.4f, j(3 t_c)/j_c = %.4f, theta(z = 1, tau = 3) = %.4f\n', ...
        Lc, tc, interp1(tks, js, tc)/jc, js(end)/jc, interp1(xs/Lc, cs(:,2), 1)/s.c0);
    Z{end+1} = xs/Lc; C{end+1} = cs/s.c0;              %#ok<SAGROW>
end
% <<pelda4_vege>>

f3 = figure('Visible', 'off');
plot(Z{1}, C{1}, 'b', 'LineWidth', 2.2); hold on; plot(Z{2}, C{2}, 'r--', 'LineWidth', 1.4); grid on
xlim([0 10]); xlabel('z = x/L_c'); ylabel('c_A/c_A^0')
legend('1. rendszer, \tau = 0,3', '1. rendszer, \tau = 3', '2. rendszer, \tau = 0,3', '2. rendszer, \tau = 3')
abra_mentes(f3, 'ch06_hasonlosag', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
fprintf('6.1: c = c0/10 mélysége: %.3e m;  j_st = %.4e kmol/(m2 s)\n', ell*(sqrt(10) - 1), jst);
t95 = 5/(6*kc)*log(20);
k1 = find(abs(jE(2:end)/jst - 1) < 0.01, 1) + 1;
fprintf('6.2: integrálmódszer (a^2 95 %%-a): t = %.4f s;  numerikus (j 1 %%-on belül): t = %.4f s\n', t95, tk(k1));
fprintf('6.3: dt_krit = %.4e s (reakció nélkül %.4e s)\n', dtkrit, dx^2/(2*p.D));  % dx = 1e-6 m
for f = [0.99 1.01]
    [~, ~, ~, jt] = diffreak_explicit(p, L, N, f*dtkrit, 1, []);
    fprintf('     dt = %.2f dt_krit: j(1 s) = %.4e\n', f, jt(end));
end
p2 = p;  p2.c0 = 2*p.c0;
fprintf('6.4: c0 kétszeres: t_c aránya %.3f, L_c aránya %.4f, j_st aránya %.4f\n', ...
    (1/(p2.k*p2.c0))/(1/kc), sqrt(p2.D/(p2.k*p2.c0))/sqrt(p.D/kc), sqrt(2/3*p2.D*p2.k*p2.c0^3)/jst);
a = 1.4e-7;  lam = 0.6;  T0 = 80;  Tk = 20;      % víz: m2/s, W/(m K), °C
T = Tk + (T0 - Tk)*erfc(1e-3/(2*sqrt(a*10)));
qh = lam*(T0 - Tk)/sqrt(pi*a*10);
fprintf('6.5: T(1 mm, 10 s) = %.2f °C;  q(10 s) = %.0f W/m2;  sqrt(a/D) = %.2f\n', T, qh, sqrt(a/p.D));
