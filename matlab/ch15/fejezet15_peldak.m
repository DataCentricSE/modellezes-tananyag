%% 15. fejezet – Anyagátadás kémiai reakcióval: kemiszorpció
% A könyv 15.1–15.4. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch15 mappából:
%   >> fejezet15_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 15.1. példa – koncentrációprofil a filmben és a gyorsítási tényező
% <<pelda1>>
z = linspace(0, 1, 201);
Halista = [0.1 0.3 1 3 10];
f1 = figure('Visible', 'off'); hold on
for Ha = Halista
    [j0, jd, prof] = film_reakcio(Ha, 1, 0, z);
    plot(z, prof, 'LineWidth', 1.5);
    fprintf('Ha = %4.1f: E = Ha/tanh(Ha) = %6.3f, a főrészbe jutó hányad jd/j0 = %.4f\n', ...
        Ha, j0, jd/j0);
end
grid on; xlabel('z = x/\delta'); ylabel('c_A/c_A^*')
legend(arrayfun(@(h) sprintf('Ha = %g', h), Halista, 'UniformOutput', false), 'Location', 'northeast')
% <<pelda1_vege>>
abra_mentes(f1, 'ch15_profil', [10 7]);

%% 15.3. példa – a gyorsítási tényező a három elmélet szerint
% <<pelda2>>
Ha = [0.1 0.3 1 2 3 10];
[Ef, Eh, Ed] = gyorsitasi_tenyezo(Ha);
fprintf('   Ha     film   Higbie  Danckwerts\n');
fprintf('%6.1f  %7.3f  %7.3f  %7.3f\n', [Ha; Ef; Eh; Ed]);
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
Hs = logspace(-2, 2, 300);  [Ef, Eh, Ed] = gyorsitasi_tenyezo(Hs);
loglog(Hs, Ef, 'b', Hs, Eh, 'r--', Hs, Ed, 'k:', 'LineWidth', 1.6); grid on
xlabel('Ha'); ylabel('E = j_{kém}/j_{fiz}'); ylim([0.8 120])
legend('film', 'penetráció (Higbie)', 'felületmegújulás (Danckwerts)', 'Location', 'northwest')
abra_mentes(f2, 'ch15_gyorsitas', [10 7]);

%% 15.2. példa – dinamikus filmmodell reakcióval és a kvázistacionárius modellek
% <<pelda3>>
p = struct('D', 1e-9, 'k', 0.1, 'l', 0.01, 'cs', 1, 'n', 100, 'dt', 0.1);
dlista = [1e-4 1e-3];  tv = [100 2500];
f3 = figure('Visible', 'off');
for i = 1:2
    p.delta = dlista(i);  p.tveg = tv(i);
    beta = p.D/p.delta;  Ha = p.delta*sqrt(p.k/p.D);  w = 1/p.l;
    [t, cF, j0] = film_reakcio_dinamikus(p);
    % kvázistacionárius filmmodell reakcióval: l dcF/dt = beta*jd(cF) - l k cF
    a = w*beta*Ha/sinh(Ha)*p.cs;  b = p.k + w*beta*Ha/tanh(Ha);   % dcF/dt = a - b cF
    cq = a/b*(1 - exp(-b*t));
    % „naiv” modell: fizikai átadás + reakció csak a főrészben
    cn = w*beta*p.cs/(w*beta + p.k)*(1 - exp(-(w*beta + p.k)*t));
    cst = a/b;
    fprintf('delta = %.1f mm, Ha = %.0f, t = %g s:\n', p.delta*1e3, Ha, t(end));
    fprintf('   cF = %.3e (dinamikus), %.3e (kvázistac.), %.3e (naiv)\n', cF(end), cq(end), cn(end));
    fprintf('   stac. cF = %.3e;  j0 = %.3e mol/(m2 s), kvázistac. %.3e\n', ...
        cst, j0(end), beta*film_reakcio(Ha, p.cs, cq(end)));
    subplot(1, 2, i)
    semilogy(t(2:end), cF(2:end), 'b', t(2:end), cq(2:end), 'r--', t(2:end), cn(2:end), 'k:', 'LineWidth', 1.6); grid on
    xlabel('t [s]'); ylabel('c_{AF} [mol/m^3]'); title(sprintf('\\delta = %.1f mm, Ha = %g', p.delta*1e3, Ha))
    ylim([1e-8 1e-1])
    legend('dinamikus', 'kvázistac. (reakció a filmben)', 'naiv', 'Location', 'southeast')
end
% <<pelda3_vege>>
abra_mentes(f3, 'ch15_dinamika', [16 7]);

%% 15.4. példa – CO2 abszorpciója NaOH-oldatban
% <<pelda4>>
k2 = 8.0e3;  cOH = 1.0;                  % m3/(kmol s) = l/(mol s); mol/l
DA = 1.9e-9;  DB = 5.3e-9;  kL = 1e-4;  % m2/s; m/s
cs = 3.4e-3;                             % CO2 egyensúlyi koncentrációja, mol/l (0,1 bar)
k1 = k2*cOH;  Ha = sqrt(k1*DA)/kL;
Einf = 1 + DB*cOH/(2*DA*cs);             % pillanatszerű reakció határa (CO2 + 2 OH-)
Ed = sqrt(1 + Ha^2);
fprintf('k1 = %.0f 1/s, Ha = %.1f, E (Danckwerts) = %.1f, E_inf = %.0f\n', k1, Ha, Ed, Einf);
jA = Ed*kL*cs*1e3;                       % mol/(m2 s); c* mol/l -> mol/m3
fprintf('j = E kL c* = %.3e mol/(m2 s);  fizikai abszorpcióval: %.3e mol/(m2 s)\n', jA, kL*cs*1e3);
% <<pelda4_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 15.1. feladat – rezsim
for k = [0.01 50 1e4]
    H = sqrt(k*1.5e-9)/2e-4;  fprintf('15.1: k = %g 1/s -> Ha = %.3f\n', k, H);
end
% 15.2. feladat – E Ha = 2-nél
[a, b, c] = gyorsitasi_tenyezo(2);  fprintf('15.2: Ha = 2: E = %.3f / %.3f / %.3f\n', a, b, c);
% 15.3. feladat – a filmben elreagáló hányad
for H = [0.3 1 3]
    [j0, jd] = film_reakcio(H, 1, 0);  fprintf('15.3: Ha = %g: a filmben elreagál %.1f %%\n', H, 100*(1 - jd/j0));
end
% 15.4. feladat – szükséges felület 1 mol/s CO2 elnyeléséhez (15.4. példa adataival)
fprintf('15.4: A = %.0f m2; fizikai abszorpcióval %.0f m2\n', 1/jA, 1/(kL*cs*1e3));
% 15.5. feladat – a felületmegújulás hatása lassú és gyors reakciónál
D5 = 2e-9;
for k = [0.01 1e3]
    for s = [5 20]
        fprintf('15.5: k = %g 1/s, s = %g 1/s: j/c* = %.3e m/s (Ha = %.3f)\n', k, s, sqrt(D5*s + D5*k), sqrt(k/s));
    end
end
