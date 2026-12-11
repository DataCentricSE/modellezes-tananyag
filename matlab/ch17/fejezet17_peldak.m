%% 17. fejezet – Szilárd–folyadék reaktor: oldódás és reakció
% A könyv 17.1–17.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch17 mappából:
%   >> fejezet17_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));
p = oldas_parameterek();

%% 17.1. példa – egy szemcse oldódása méretfüggő átadási tényezővel
% <<pelda1>>
cs = p.cs_ref;                                    % c_A = 0 (a reakció elfogyasztja)
for r0 = [50 100 200]*1e-6
    [b, Sh, Re, v] = atadasi_tenyezo_szemcse(r0, p);
    % dr/dt = -beta(r) M c*/rho  ->  t = integrál rho/(beta(r) M c*) dr  (l0 ... r0)
    te = integral(@(r) p.rhosz./(atadasi_tenyezo_szemcse(r, p)*p.M*cs), p.l0, r0, 'RelTol', 1e-10);
    tSh2 = p.rhosz*r0^2/(2*p.M*p.D*cs);           % Sh = 2: r dr/dt = -D M c*/rho
    fprintf('r0 = %3.0f µm: v = %.2f mm/s, Re = %.3f, Sh = %.2f -> t = %5.0f s (Sh = 2: %5.0f s)\n', ...
        r0*1e6, v*1e3, Re, Sh, te, tSh2);
end
% <<pelda1_vege>>

%% 17.2. példa – szakaszos reaktor szemcseméret-eloszlással, reakcióval és hőmérleggel
% <<pelda2>>
n = 40;  rk = linspace(40e-6, 260e-6, n).';                       % méretosztályok [m]
psi0 = exp(-(rk - 150e-6).^2/(2*40e-6^2));                       % alak: normális, 150 ± 40 µm
m0 = 60;                                                          % szilárd anyag [kg]
N = psi0/sum(psi0.*p.rhosz*4/3*pi.*rk.^3)*m0;                     % szemcseszám osztályonként
nA0 = m0/p.M;
fprintf('szemcseszám N_t = %.4g, átlagos sugár %.1f µm, A összesen %.0f mol, B %.0f mol\n', ...
    sum(N), sum(N.*rk)/sum(N)*1e6, nA0, p.cB0*p.VF);
y0 = [rk; 0; p.cB0; 0; p.Tref; p.TH0];
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-10);
tv = linspace(0, 3600, 361);
[t, Y] = ode45(@(t, y) oldas_reaktor(t, y, p, N), tv, y0, opt);
R = Y(:, 1:n);  el = R > p.l0;
VS = (R.^3.*el)*N*4/3*pi;  Nt = el*N;                             % 3. és 0. momentum
X = 1 - VS*p.rhosz/m0;                                            % feloldódott hányad
i90 = find(X >= 0.9, 1);  i99 = find(X >= 0.99, 1);
fprintf('90 %% oldódás: %.0f s, 99 %%: %.0f s; max. T = %.2f °C (t = %.0f s)\n', ...
    t(i90), t(i99), max(Y(:, n+4)) - 273.15, t(Y(:, n+4) == max(Y(:, n+4))));
[cmax, im] = max(Y(:, n+1));
fprintf('max. cA = %.2f mol/m3 (t = %.0f s)\n', cmax, t(im));
fprintf('t = 3600 s: N_t = %.3g, cA = %.2f, cB = %.1f, cC = %.1f mol/m3, T = %.2f °C\n', ...
    Nt(end), Y(end, n+1), Y(end, n+2), Y(end, n+3), Y(end, n+4) - 273.15);
fprintf('anyagmérleg: A szilárd + oldott + C = %.2f mol (kezdetben %.2f)\n', ...
    VS(end)*p.rhosz/p.M + p.VF*(Y(end, n+1) + Y(end, n+3)), nA0);
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1, 2, 1); hold on
for tt = [0 300 900 1800]
    j = find(t >= tt, 1);  ok = el(j, :);  rj = R(j, ok).';
    plot(rj*1e6, N(ok)./gradient(rj*1e6), '.-', 'LineWidth', 1.2)   % psi(r,t) = N_i/(dr_i)
end
grid on; xlabel('r [µm]'); ylabel('\psi(r,t) [1/µm]'); title('szemcseméret-eloszlás')
legend('t = 0', '300 s', '900 s', '1800 s', 'Location', 'northeast')
subplot(1, 2, 2)
plot(t/60, X, 'k', t/60, Y(:, n+1)/p.cs_ref, 'b--', t/60, Y(:, n+3)/(nA0/p.VF), 'r-.', 'LineWidth', 1.5); grid on
xlabel('t [min]'); ylabel('dimenziótlan'); ylim([0 1.05])
legend('feloldódott hányad', 'c_A/c^*', 'c_C/(n_{A0}/V_F)', 'Location', 'southeast')
abra_mentes(f1, 'ch17_oldas', [16 7]);
f2 = figure('Visible', 'off');
plot(t/60, Y(:, n+4) - 273.15, 'r', t/60, Y(:, n+5) - 273.15, 'b--', 'LineWidth', 1.5); grid on
xlabel('t [min]'); ylabel('T [°C]'); legend('reaktor', 'köpeny')
abra_mentes(f2, 'ch17_homerseklet', [10 6.5]);

%% 17.3. példa – reakció nélkül: az oldhatóság korlátja
% <<pelda3>>
p0 = p;  p0.k_ref = 0;
[t0, Y0] = ode45(@(t, y) oldas_reaktor(t, y, p0, N), tv, y0, opt);
VS0 = ((Y0(:, 1:n).^3).*(Y0(:, 1:n) > p.l0))*N*4/3*pi;
fprintf('reakció nélkül t = 3600 s: cA = %.2f mol/m3, feloldódott %.2f kg (%.1f %%)\n', ...
    Y0(end, n+1), m0 - VS0(end)*p.rhosz, 100*(1 - VS0(end)*p.rhosz/m0));
% <<pelda3_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
[b1, Sh1, Re1, v1] = atadasi_tenyezo_szemcse(100e-6, p);
fprintf('17.1: r = 100 µm: v = %.2f mm/s, Re = %.3f, Sc = %.0f, Sh = %.2f, beta = %.3e m/s\n', ...
    v1*1e3, Re1, p.mu/(p.rhoF*p.D), Sh1, b1);
fprintf('17.2: adiabatikus hőmérséklet-emelkedés dT_ad = %.2f K\n', ...
    nA0*(-p.dHR - p.dHold)/(p.VF*p.rhoF*p.cpF));
fprintf('17.3: reakció nélkül oldható tömeg c* V M = %.2f kg\n', p.cs_ref*p.VF*p.M);
fprintf('17.4: N_t(0) = %.4g, átlagos térfogat-egyenértékű sugár %.1f µm\n', sum(N), ...
    (sum(N.*rk.^3)/sum(N))^(1/3)*1e6);
cs40 = p.cs_ref*exp(-p.dHold/p.R*(1/313.15 - 1/p.Tref));  k40 = p.k_ref*exp(-p.E/p.R*(1/313.15 - 1/p.Tref));
fprintf('17.5: 40 °C-on c* = %.1f mol/m3, k = %.3e m3/(mol s)\n', cs40, k40);
