%% II. kötet, 5. fejezet – Dimenziócsökkentés: PCA, PCR, PLS
% Futtatás a matlab/k2/ch05 mappából:  >> fejezet05_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'), fullfile('..', 'ch02'), fullfile('..', 'ch04'));   % corr_, rmse_
adat = fullfile('..', '..', '..', 'adatok');

%% 5.1. példa – főkomponens-elemzés lépésenként (kétváltozós adatsor)
% <<pelda1>>
X = [1 2; 3 3; 3 5; 5 4; 5 6; 6 5; 8 7; 9 8];
xm = mean(X);  Phi = X - xm;                     % 1-2. lépés: átlag, centrálás
S = Phi.'*Phi/(size(X, 1) - 1);                 % 3. lépés: kovarianciamátrix
[U, L] = eig(S);  [lam, o] = sort(diag(L), 'descend');  U = U(:, o);   % 4. lépés: csökkenő sorrend
U = U.*sign(U(1, :));                           % előjel-konvenció: az első elem pozitív
Y = Phi*U;                                      % score-ok (az új koordináták)
fprintf('átlag: %s\n', sprintf('%.3f ', xm));
fprintf('kovarianciamátrix: [%.3f %.3f; %.3f %.3f]\n', S.');
fprintf('sajátértékek: %.3f, %.3f; magyarázott variancia: %.1f %%, %.1f %%\n', lam, 100*lam/sum(lam));
fprintf('u1 = [%.3f %.3f], u2 = [%.3f %.3f]\n', U(:, 1), U(:, 2));
fprintf('az első három minta score-jai (y1, y2): %s\n', sprintf('(%.3f, %.3f) ', Y(1:3, :).'));
% <<pelda1_vege>>

%% 5.2. példa – a desztillációs torony 26 bemenetének főkomponensei
% <<pelda2>>
fd = fullfile(adat, 'distillation-tower.csv');
Dm = readmatrix(fd, 'NumHeaderLines', 1, 'Delimiter', ',');
fid = fopen(fd);  nevek = strsplit(fgetl(fid), ',');  fclose(fid);  nevek = nevek(2:end-1);
Xd = Dm(:, 2:end-1);  yd = Dm(:, end);
Zd = (Xd - mean(Xd))./std(Xd);                    % standardizálás
[~, Sd, Vd] = svd(Zd, 'econ');                    % PCA szinguláris felbontással
Vd = Vd.*sign(sum(Vd));                           % előjel-konvenció
ld = diag(Sd).^2/(size(Zd, 1) - 1);  kum = cumsum(ld)/sum(ld);
fprintf('sajátértékek (1-6): %s\n', sprintf('%.3f ', ld(1:6)));
fprintf('kumulált magyarázott variancia (1-6): %s\n', sprintf('%.3f ', kum(1:6)));
K90 = find(kum >= 0.9, 1);  fprintf('a variancia 90 %%-ához %d főkomponens kell\n', K90);
Td = Zd*Vd(:, 1:2);
for k = 1:2
    [~, o] = sort(abs(Vd(:, k)), 'descend');
    fprintf('PC%d legnagyobb loadingjai: %s\n', k, strjoin(arrayfun(@(i) sprintf('%s (%+.2f)', nevek{i}, Vd(i, k)), ...
        o(1:3).', 'UniformOutput', false), ', '));
    fprintf('     korreláció a gőznyomással: %+.3f\n', corr_(Td(:, k), yd));
end
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
subplot(1, 3, 1); bar(ld(1:10)/sum(ld)*100); hold on; plot(1:10, 100*kum(1:10), 'ro-'); grid on
xlabel('főkomponens'); ylabel('magyarázott variancia [%]'); title('könyökábra')
subplot(1, 3, 2); scatter(Td(:, 1), Td(:, 2), 10, yd, 'filled'); colorbar; grid on
xlabel('PC1 score'); ylabel('PC2 score'); title('score-ok (szín: gőznyomás)')
subplot(1, 3, 3); plot(Vd(:, 1), Vd(:, 2), 'b.'); hold on
for i = 1:numel(nevek), text(Vd(i, 1), Vd(i, 2), nevek{i}, 'FontSize', 5); end
grid on; xlabel('PC1 loading'); ylabel('PC2 loading'); title('loadingok')
abra_mentes(f1, 'k2_ch05_pca_torony', [17 6]);

%% 5.3. példa – folyamatmonitorozás PCA-val: Hotelling-T2 és SPE (Q) a CSTR-en
% <<pelda3>>
s = 12345;
[Xn, s] = cstr_adatok(500, '', s);              % 500 normál üzemi minta (tanítóadat)
mu = mean(Xn);  sd = std(Xn);  Z = (Xn - mu)./sd;
[~, Sz, Vz] = svd(Z, 'econ');  lz = diag(Sz).^2/(size(Z, 1) - 1);  kz = cumsum(lz)/sum(lz);
K = find(kz >= 0.9, 1);  P = Vz(:, 1:K);
fprintf('sajátértékek: %s\nkumulált: %s -> K = %d\n', sprintf('%.3f ', lz), sprintf('%.3f ', kz), K);
T2 = sum((Z*P).^2./lz(1:K).', 2);  SPE = sum((Z - Z*(P*P.')).^2, 2);
hT = kvantilis(T2, 0.99);  hQ = kvantilis(SPE, 0.99);  % 99 %-os empirikus határok
fprintf('határok: T2 = %.2f, SPE = %.4f\n', hT, hQ);
hibak = {'', 'hutes', 'szenzor', 'katalizator', 'betap'};
cimke = {'normál', 'hűtés romlik', 'T-szenzor +1,5 K', 'katalizátor', 'betáplálás'};
T2t = [];  SPEt = [];
fprintf('%-18s %8s %8s %8s\n', 'eset', 'T2 [%]', 'SPE [%]', 'együtt');
for h = 1:numel(hibak)
    [Xt, s] = cstr_adatok(100, hibak{h}, s);  Zt = (Xt - mu)./sd;
    t2 = sum((Zt*P).^2./lz(1:K).', 2);  spe = sum((Zt - Zt*(P*P.')).^2, 2);
    T2t = [T2t; t2];  SPEt = [SPEt; spe];        %#ok<AGROW>
    fprintf('%-18s %8.0f %8.0f %8.0f\n', cimke{h}, 100*mean(t2 > hT), 100*mean(spe > hQ), ...
        100*mean(t2 > hT | spe > hQ));
end
% <<pelda3_vege>>
f2 = figure('Visible', 'off');
subplot(2, 1, 1); semilogy(T2t, 'b.-', 'MarkerSize', 4); hold on; plot([1 500], [hT hT], 'r--'); grid on
ylabel('T^2'); xlim([1 500]);
for h = 1:4, plot(100*h*[1 1] + 0.5, [1e-2 1e3], 'k:'); end
for h = 1:5, text(100*h - 75, 300, cimke{h}, 'FontSize', 7); end
subplot(2, 1, 2); semilogy(SPEt, 'b.-', 'MarkerSize', 4); hold on; plot([1 500], [hQ hQ], 'r--'); grid on
ylabel('SPE'); xlabel('mintaszám'); xlim([1 500]);
for h = 1:4, plot(100*h*[1 1] + 0.5, [1e-3 1e2], 'k:'); end
abra_mentes(f2, 'k2_ch05_monitorozas', [16 9]);

%% 5.4. példa – PCR és PLS: a debutanizer dinamikus soft sensora
% <<pelda4>>
B = readmatrix(fullfile(adat, 'debutanizer.csv'));  U = B(:, 1:7);  yb = B(:, 8);  nb = numel(yb);
kesl = [0 5 10 15 20];  F = [];
for l = kesl, F = [F, U(21 - l:nb - l, :)]; end %#ok<AGROW>
yy = yb(21:end);  h = floor(numel(yy)/2);
Xtr = F(1:h, :);  ytr = yy(1:h);  Xte = F(h + 1:end, :);  yte = yy(h + 1:end);
Kmax = 20;  nf = 5;  n = numel(ytr);  f = floor((0:n - 1).'*nf/n) + 1;
cvr = zeros(Kmax, 2);                             % blokkos 5-szörös keresztvalidáció
for k = 1:nf
    t = f ~= k;  v = f == k;  m1 = mean(Xtr(t, :));  s1 = std(Xtr(t, :));  ym = mean(ytr(t));
    Zt = (Xtr(t, :) - m1)./s1;  Zv = (Xtr(v, :) - m1)./s1;
    for kk = 1:Kmax
        cvr(kk, 1) = cvr(kk, 1) + sum((ytr(v) - ym - Zv*pcr_illeszt(Zt, ytr(t) - ym, kk)).^2);
        cvr(kk, 2) = cvr(kk, 2) + sum((ytr(v) - ym - Zv*pls1_nipals(Zt, ytr(t) - ym, kk)).^2);
    end
end
cvr = sqrt(cvr/n);
m1 = mean(Xtr);  s1 = std(Xtr);  ym = mean(ytr);  Ztr = (Xtr - m1)./s1;  Zte = (Xte - m1)./s1;
ter = zeros(Kmax, 2);
for kk = 1:Kmax
    ter(kk, 1) = rmse_(yte, ym + Zte*pcr_illeszt(Ztr, ytr - ym, kk));
    ter(kk, 2) = rmse_(yte, ym + Zte*pls1_nipals(Ztr, ytr - ym, kk));
end
fprintf('%-3s %9s %9s %9s %9s\n', 'K', 'PCR CV', 'PCR teszt', 'PLS CV', 'PLS teszt');
for kk = [1 2 3 4 5 6 8 10 15 20], fprintf('%-3d %9.4f %9.4f %9.4f %9.4f\n', kk, cvr(kk, 1), ter(kk, 1), cvr(kk, 2), ter(kk, 2)); end
[~, Kp] = min(cvr(:, 1));  [~, Kl] = min(cvr(:, 2));
fprintf('CV szerint: PCR K = %d (teszt RMSE %.4f), PLS K = %d (teszt RMSE %.4f); OLS (35 bemenet): %.4f\n', ...
    Kp, ter(Kp, 1), Kl, ter(Kl, 2), rmse_(yte, ym + Zte*(Ztr\(ytr - ym))));
% <<pelda4_vege>>
f3 = figure('Visible', 'off');
plot(1:Kmax, cvr(:, 1), 'bo--', 1:Kmax, ter(:, 1), 'bo-', 1:Kmax, cvr(:, 2), 'rs--', 1:Kmax, ter(:, 2), 'rs-', ...
    'MarkerSize', 4, 'LineWidth', 1.1); grid on
xlabel('a látens változók száma (K)'); ylabel('RMSE')
legend('PCR, keresztvalidáció', 'PCR, teszt', 'PLS, keresztvalidáció', 'PLS, teszt', 'Location', 'northeast')
abra_mentes(f3, 'k2_ch05_pcr_pls', [13 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
X1 = [1 2; 3 4; 5 6];  S1 = cov(X1);  [U1, L1] = eig(S1);  [l1, o] = sort(diag(L1), 'descend');  U1 = U1(:, o);  l1 = round(l1*1e10)/1e10 + 0;
U1 = U1.*sign(U1(1, :));
fprintf('5.1: S = [%g %g; %g %g], sajátértékek %g, %g; u1 = [%.3f %.3f], u2 = [%.3f %.3f]; score-ok y1 = %s\n', ...
    S1.', l1, U1(:, 1), U1(:, 2), sprintf('%.3f ', (X1 - mean(X1))*U1(:, 1)));
fprintf('5.2: sum(SPE)/(n-1) = %.5f; az elhagyott sajátértékek összege = %.5f\n', sum(SPE)/(size(Z, 1) - 1), sum(lz(K + 1:end)));
fprintf('5.3: torony: PC1 %.1f %%; 90 %%-hoz K = %d, 95 %%-hoz K = %d, 99 %%-hoz K = %d\n', 100*ld(1)/sum(ld), ...
    find(kum >= 0.9, 1), find(kum >= 0.95, 1), find(kum >= 0.99, 1));
P2 = Vz(:, 1:2);  h2T = kvantilis(sum((Z*P2).^2./lz(1:2).', 2), 0.99);  h2Q = kvantilis(sum((Z - Z*(P2*P2.')).^2, 2), 0.99);
r2 = zeros(1, 5);
s2 = 12345;  [~, s2] = cstr_adatok(500, '', s2);  % ugyanazok a tesztminták, K = 2 főkomponenssel
for h = 1:5
    [Xt, s2] = cstr_adatok(100, hibak{h}, s2);  Zt = (Xt - mu)./sd;
    r2(h) = 100*mean(sum((Zt*P2).^2./lz(1:2).', 2) > h2T | sum((Zt - Zt*(P2*P2.')).^2, 2) > h2Q);
end
fprintf('5.4: K = 2: jelzési arány (normál, hűtés, szenzor, katalizátor, betáplálás): %s %%\n', sprintf('%.0f ', r2));
w1 = Ztr.'*(ytr - ym);  w1 = w1/norm(w1);  [~, o] = sort(abs(w1), 'descend');
vn = arrayfun(@(i) sprintf('u%d(t-%d)', mod(i - 1, 7) + 1, kesl(ceil(i/7))), o(1:5).', 'UniformOutput', false);
fprintf('5.5: az első PLS-súlyvektor legnagyobb elemei: %s\n', strjoin(arrayfun(@(j) sprintf('%s %+.3f', vn{j}, w1(o(j))), ...
    1:5, 'UniformOutput', false), ', '));
