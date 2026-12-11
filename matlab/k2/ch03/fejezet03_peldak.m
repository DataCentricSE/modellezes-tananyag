%% II. kötet, 3. fejezet – Hiányzó adatok és adatelőkészítés
% Futtatás a matlab/k2/ch03 mappából:  >> fejezet03_peldak
clear; close all; clc
addpath(fullfile('..', '..', 'kozos'));
B = readmatrix(fullfile('..', '..', '..', 'adatok', 'debutanizer.csv'));   % u1..u7, y
y = B(:, 8);  u3 = B(:, 3);  n = numel(y);

%% 3.1. példa – hiányzási mechanizmusok és a torzítás
% <<pelda1>>
r = vdc(n, 7);                                   % egyenletes, determinisztikus „véletlen” sorozat
p80 = @(x) interp1(((1:n).' - 0.5)/n, sort(x), 0.8);
hi.MCAR = r < 0.2;                               % 20 % teljesen véletlenszerűen hiányzik
hi.MAR = u3 > p80(u3);                           % hiányzik, ha a refluxáram nagy (megfigyelt változó)
hi.MNAR = y > p80(y);                            % hiányzik, ha maga a butántartalom nagy
fprintf('valódi átlag: %.4f, szórás: %.4f\n', mean(y), std(y));
for m = fieldnames(hi).'
    h = hi.(m{1});
    fprintf('%-5s %4d hiányzó (%.1f %%); a megmaradtak átlaga %.4f (%+.1f %%), szórása %.4f\n', ...
        m{1}, sum(h), 100*mean(h), mean(y(~h)), 100*(mean(y(~h))/mean(y) - 1), std(y(~h)));
end
% <<pelda1_vege>>

%% 3.2. példa – pótlási módszerek összehasonlítása (MCAR, 20 %)
% <<pelda2>>
h = hi.MCAR;  ym = y;  ym(h) = NaN;
X = [ones(n, 1) B(:, 1:7)];
b = X(~h, :)\y(~h);                              % regresszió a teljes esetekből
P = struct();
P.atlag = ym;  P.atlag(h) = mean(ym(~h));
P.median = ym;  P.median(h) = median(ym(~h));
P.LOCF = fillmissing(fillmissing(ym, 'previous'), 'next');   % az első hiányzó értéket a következővel
P.linearis = fillmissing(ym, 'linear');
P.regresszio = ym;  P.regresszio(h) = X(h, :)*b;
fprintf('%-11s %9s %9s %9s\n', 'módszer', 'RMSE', 'szórás', 'sd-arány');
for m = fieldnames(P).'
    yi = P.(m{1});
    fprintf('%-11s %9.5f %9.5f %9.3f\n', m{1}, sqrt(mean((yi(h) - y(h)).^2)), std(yi), std(yi)/std(y));
end
% <<pelda2_vege>>
f1 = figure('Visible', 'off');
i0 = 1001:1150;
plot(i0, y(i0), 'k', 'LineWidth', 1.2); hold on
plot(i0(h(i0)), P.atlag(i0(h(i0))), 'bs', i0(h(i0)), P.linearis(i0(h(i0))), 'ro', ...
     i0(h(i0)), P.regresszio(i0(h(i0))), 'g^', 'MarkerSize', 4)
grid on; xlabel('mintaszám'); ylabel('y (C_4-tartalom, skálázott)')
legend('valódi', 'átlag', 'lineáris interpoláció', 'regresszió', 'Location', 'northwest')
abra_mentes(f1, 'k2_ch03_potlas', [14 6.5]);

%% 3.3. példa – skálázás és késleltetett jellemzők
% <<pelda3>>
z = (B - mean(B))./std(B);                       % z-pontszám
mm = (B - min(B))./(max(B) - min(B));            % min-max skálázás
fprintf('z-pontszám: átlagok max |.| = %.1e, szórások: %s\n', max(abs(mean(z))), sprintf('%.2f ', std(z)));
fprintf('min-max: tartomány [%.2f, %.2f]\n', min(mm(:)), max(mm(:)));
lag = 0:2:20;  c5 = zeros(size(lag));
for k = 1:numel(lag)
    c = corrcoef(B(1:end-lag(k), 5), y(1+lag(k):end));  c5(k) = c(1, 2);
end
fprintf('y(t) és u5(t - k) korrelációja:\n  k = %s\n  r = %s\n', sprintf('%6d ', lag), sprintf('%+6.3f ', c5));
% <<pelda3_vege>>

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
fprintf('3.1: u3 átlaga ahol y hiányzik / megvan: MAR %.4f / %.4f, MCAR %.4f / %.4f\n', ...
    mean(u3(hi.MAR)), mean(u3(~hi.MAR)), mean(u3(hi.MCAR)), mean(u3(~hi.MCAR)));
fprintf('3.2: 8 változó, 5 %% független hiány: teljes sorok aránya %.4f\n', 0.95^8);
no = sum(~h);  fprintf('3.3: átlaggal pótolt szórás / eredeti (elmélet): %.4f\n', sqrt((no - 1)/(n - 1))*std(y(~h))/std(y));
hb = false(n, 1);  hb(1201:1250) = true;  yb = y;  yb(hb) = NaN;
yl = fillmissing(yb, 'linear');  yp = fillmissing(fillmissing(yb, 'previous'), 'next');  yr = yb;  yr(hb) = X(hb, :)*(X(~hb, :)\y(~hb));
fprintf('3.4: 50 mintás blokk: RMSE lineáris %.4f, LOCF %.4f, regresszió %.4f\n', ...
    sqrt(mean((yl(hb) - y(hb)).^2)), sqrt(mean((yp(hb) - y(hb)).^2)), sqrt(mean((yr(hb) - y(hb)).^2)));
fprintf('3.5: eredeti tartományok:\n     min %s\n     max %s\n', sprintf('%.2f ', min(B)), sprintf('%.2f ', max(B)));
