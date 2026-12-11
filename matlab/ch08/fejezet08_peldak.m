%% 8. fejezet – Mikrokeveredés
% A könyv 8.1–8.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch08 mappából:
%   >> fejezet08_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'), fullfile('..', 'ch07'));

%% 8.1. példa – dugóáram + TKE és TKE + dugóáram: azonos E(t), eltérő konverzió
% <<pelda1>>
k1 = 0.1;  k2 = 0.1;  cbe = 1;                     % 1/h; m3/(kmol h); kmol/m3
dugo1 = @(c, t) c*exp(-k1*t);           tke1 = @(c, t) c/(1 + k1*t);
dugo2 = @(c, t) c./(1 + k2*c*t);        tke2 = @(c, t) (-1 + sqrt(1 + 4*k2*t*c))/(2*k2*t);
tau = (1:70).';  c = zeros(numel(tau), 4);
for i = 1:numel(tau)
    h = tau(i)/2;                                  % a két elem egyforma tartózkodási idejű
    c(i,:) = [tke1(dugo1(cbe, h), h), dugo1(tke1(cbe, h), h), ...
              tke2(dugo2(cbe, h), h), dugo2(tke2(cbe, h), h)];
end
for i = [10 30 70]
    j = find(tau == i);
    fprintf('tau = %2d h: 1. rend: D+T %.4f, T+D %.4f;  2. rend: D+T %.4f, T+D %.4f kmol/m3\n', ...
        i, c(j,:));
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
subplot(1,2,1); semilogy(tau, c(:,1), 'b', tau, c(:,2), 'r--', 'LineWidth', 1.6); grid on
xlabel('\tau [h]'); ylabel('c_{ki} [kmol/m^3]'); title('elsőrendű reakció'); legend('dugó + TKE', 'TKE + dugó')
subplot(1,2,2); semilogy(tau, c(:,3), 'b', tau, c(:,4), 'r--', 'LineWidth', 1.6); grid on
xlabel('\tau [h]'); ylabel('c_{ki} [kmol/m^3]'); title('másodrendű reakció'); legend('dugó + TKE', 'TKE + dugó')
abra_mentes(f1, 'ch08_sorrend', [16 7]);

%% 8.2. példa – Zwietering határesetei a háromelemű kaszkád eloszlásával
% <<pelda2>>
k = 2.5;  cbe = 1;  tau = 3;                       % m3/(kmol h), kmol/m3, h
r = @(c) -k*c.^2;
for N = [1 3]
    Ef = @(t) kaszkad_E(t, N, tau);
    Sf = @(t) exp(-N*t/tau).*polyval(fliplr(1./factorial(0:N-1)), N*t/tau);   % 1 - F(t)
    tt = linspace(0, 20*tau, 60001).';
    cseg = trapz(tt, cbe./(1 + k*cbe*tt).*Ef(tt));
    cmax = max_kevert(r, Ef, Sf, cbe, 20*tau);
    fprintf('N = %d: szegregált c = %.4f, maximálisan kevert c = %.4f kmol/m3\n', N, cseg, cmax);
end
% <<pelda2_vege>>

%% 8.3. példa – koaleszcencia–rediszperzió modell (Monte-Carlo), külön betáplálás
% <<pelda3>>
rng(2026);                                         % reprodukálható véletlenszámok
p = struct('N', 1000, 'dt', 0.01, 'thmax', 10, 'I', 0, 'Da', 5, ...
           'cA0', 1, 'cB0', 1, 'kulon', true);
Ilista = [0 2 10 50 200];  eredm = zeros(numel(Ilista), 1);
for i = 1:numel(Ilista)
    p.I = Ilista(i);
    [th, cA, cB] = curl_modell(p);
    eredm(i) = mean(cA(th > 5));                   % időátlag a beállás után
    fprintf('I = %3d: <cA> = %.4f kmol/m3 (5 < theta < 10 átlag)\n', p.I, eredm(i));
    TH{i} = th;  CA{i} = cA;                       %#ok<SAGROW>
end
cmikro = (-1 + sqrt(1 + 4*p.Da*0.5))/(2*p.Da);     % tökéletes mikrokeveredés: Da*c^2 + c - 0,5 = 0
fprintf('tökéletes mikrokeveredés (TKE): cA = %.4f;  teljes szegregáció: cA = 0,5000 kmol/m3\n', cmikro);
% <<pelda3_vege>>
f3 = figure('Visible', 'off'); hold on
for i = 1:numel(Ilista), plot(TH{i}, CA{i}, 'LineWidth', 1.1); end
plot([0 10], [cmikro cmikro], 'k--', 'LineWidth', 1.2); grid on; box on
xlabel('\theta = t/\tau'); ylabel('\langle c_A \rangle [kmol/m^3]'); ylim([0 0.6])
legend([arrayfun(@(I) sprintf('I = %d', I), Ilista, 'UniformOutput', false), {'mikrokevert TKE'}], 'Location', 'southeast')
abra_mentes(f3, 'ch08_curl', [12 8]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 8.1. feladat – az átlagos sebesség és a kevert elem sebessége (Jensen-egyenlőtlenség)
c1 = 0.2;  c2 = 0.8;
for n = [0.5 1 2]
    fprintf('8.1: n = %.1f: átlagos sebesség/k = %.4f, kevert elem sebessége/k = %.4f\n', ...
        n, (c1^n + c2^n)/2, ((c1 + c2)/2)^n);
end
% 8.2. feladat – elsőrendű reakció: a két határeset egybeesik
kk = 1;  Ef = @(t) kaszkad_E(t, 3, 3);
Sf = @(t) exp(-t).*(1 + t + t.^2/2);
tt = linspace(0, 60, 60001).';
fprintf('8.2: szegregált %.4f, maximálisan kevert %.4f, kaszkád 1/(1+k tau_i)^3 = %.4f\n', ...
    trapz(tt, exp(-kk*tt).*Ef(tt)), max_kevert(@(c) -kk*c, Ef, Sf, 1, 60), 1/(1 + kk)^3);
% 8.3. feladat – feles rendű reakció TKE-ben
kh = 0.5;  Ef = @(t) exp(-t/3)/3;  Sf = @(t) exp(-t/3);
csz = @(t) max(1 - kh*t/2, 0).^2;                  % szakaszos: sqrt(c) = 1 - k t/2
fprintf('8.3: szegregált %.4f, maximálisan kevert (TKE) %.4f kmol/m3\n', ...
    trapz(tt, csz(tt).*Ef(tt)), max_kevert(@(c) -kh*sqrt(max(c, 0)), Ef, Sf, 1, 60));
% 8.4. feladat – előkevert betáplálás a Curl-modellben (I = 0 és I = 10)
rng(2026);  p.kulon = false;
for I = [0 10]
    p.I = I;  [th, cA] = curl_modell(p);
    fprintf('8.4: előkevert betáplálás, I = %2d: <cA> = %.4f\n', I, mean(cA(th > 5)));
end
tt = linspace(0, 60, 60001).';
fprintf('     elmélet: szegregált %.4f, mikrokevert %.4f\n', ...
    trapz(tt, 0.5./(1 + p.Da*0.5*tt).*exp(-tt)), cmikro);
% 8.5. feladat – az elemszám hatása a szórásra (I = 10, külön betáplálás)
p.kulon = true;  p.I = 10;
for Nn = [250 1000 4000]
    rng(2026);  p.N = Nn;  [th, cA] = curl_modell(p);
    fprintf('8.5: N = %4d: <cA> = %.4f, szórás (5 < theta < 10) = %.4f\n', Nn, mean(cA(th > 5)), std(cA(th > 5)));
end
