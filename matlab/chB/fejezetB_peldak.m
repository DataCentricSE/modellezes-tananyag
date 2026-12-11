%% B függelék – Numerikus módszerek: merev differenciálegyenletek
% Futtatás a matlab/chB mappából:  >> fejezetB_peldak
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% B.1. példa – explicit és implicit megoldó merev feladaton
% <<pelda1>>
y0 = [1; 0; 0];  opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-10, 'Refine', 1);
for tv = [1 40]
    tic;  [t1, y1] = ode45(@robertson, [0 tv], y0, opt);  c1 = toc;
    try
        tic;  [t2, y2] = ode15s(@robertson, [0 tv], y0, opt);  c2 = toc;  nev = 'ode15s';
    catch
        tic;  [t2, y2] = ode23s(@robertson, [0 tv], y0, opt);  c2 = toc;  nev = 'ode23s';
    end
    fprintf('t = %2d: ode45 %6d lépés, y = [%.4f %.3e %.4f]\n', tv, numel(t1) - 1, y1(end, :));
    fprintf('        %s %5d lépés, y = [%.4f %.3e %.4f]\n', nev, numel(t2) - 1, y2(end, :));
end
J = [-0.04 1e4*y2(end,3) 1e4*y2(end,2); 0.04 -1e4*y2(end,3)-6e7*y2(end,2) -1e4*y2(end,2); 0 6e7*y2(end,2) 0];
ev = eig(J);
ev = sort(real(ev));
fprintf('a Jacobi-mátrix sajátértékei t = 40-nél: %.3e, %.3e és 0 (anyagmegmaradás)\n', ev(1), ev(2));
fprintf('merevségi arány: %.2e\n', ev(1)/ev(2));
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
loglog(t2(2:end), y2(2:end, 1), 'b', t2(2:end), 1e4*y2(2:end, 2), 'r--', t2(2:end), y2(2:end, 3), 'k-.', 'LineWidth', 1.5)
grid on; xlabel('t'); ylabel('koncentráció'); legend('y_1', '10^4 y_2', 'y_3', 'Location', 'west')
abra_mentes(f1, 'chB_robertson', [10 7]);
