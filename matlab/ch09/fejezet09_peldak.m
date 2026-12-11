%% 9. fejezet – Diszperz rendszerek: Monte-Carlo szimuláció
% A könyv 9.1–9.3. kidolgozott példái, a fejezet ábrái és a feladatok
% ellenőrző számításai. Futtatás a matlab/ch09 mappából:
%   >> fejezet09_peldak
% A „% <<név>>” sorok a könyvbe átvett részleteket jelölik.
clear; close all; clc
addpath(fullfile('..', 'kozos'));

%% 9.1. példa – Monte-Carlo integrálás: pi becslése álvéletlen és kvázi-véletlen pontokkal
% <<pelda1>>
rng(2026);
Nlista = round(logspace(2, 5, 7));
P = rand(max(Nlista), 2);                          % álvéletlen pontok
H = halton(max(Nlista), [2 3]);                     % Halton-pontok
hibaP = zeros(size(Nlista));  hibaH = hibaP;
for i = 1:numel(Nlista)
    n = Nlista(i);
    piP = 4*mean(sum(P(1:n,:).^2, 2) <= 1);
    piH = 4*mean(sum(H(1:n,:).^2, 2) <= 1);
    hibaP(i) = abs(piP - pi);  hibaH(i) = abs(piH - pi);
    fprintf('N = %6d: álvéletlen %.5f (hiba %.1e), Halton %.5f (hiba %.1e)\n', n, piP, hibaP(i), piH, hibaH(i));
end
% <<pelda1_vege>>
f1 = figure('Visible', 'off');
loglog(Nlista, hibaP, 'bo-', Nlista, hibaH, 'rs-', Nlista, 4*sqrt(pi/4*(1 - pi/4))./sqrt(Nlista), 'k--', 'LineWidth', 1.3)
grid on; xlabel('N (mintapontok száma)'); ylabel('|\pi_{becsült} - \pi|')
legend('álvéletlen', 'Halton', '4\sigma_p/\surdN', 'Location', 'southwest')
abra_mentes(f1, 'ch09_mc_integral', [10 7]);

%% 9.2. példa – jelzőanyag elkeveredése (eseményvezérelt Monte-Carlo)
% <<pelda2>>
rng(2026);
N = 1000;  M = 100;                                % elemek, jelzőanyagot tartalmazó elemek
c0 = zeros(N, 1);  c0(1:M) = 1;                    % a teljes jelzőanyag-mennyiség 100 egység
mentes = [1 1000:1000:20000];
[c1, cv1] = jelzoanyag_mc(c0, 20000, 'teljes', mentes);
[c2, cv2] = jelzoanyag_mc(c0, 20000, 'veletlen', mentes);
cv0 = std(c0)/mean(c0);
elm1 = cv0*(1 - 1/(N-1)).^(mentes/2);              % elméleti lecsengés (a szórás a szórásnégyzet gyöke)
elm2 = cv0*(1 - (2/3)/(N-1)).^(mentes/2);
fprintf('kezdeti CV = %.4f;  összes mennyiség: kezdet %.4f, vég %.4f / %.4f\n', cv0, sum(c0), sum(c1), sum(c2));
for g = [5000 10000 20000]
    k = find(mentes == g);
    fprintf('g = %5d: CV teljes %.4f (elmélet %.4f);  CV véletlen omega %.4f (elmélet %.4f)\n', ...
        g, cv1(k), elm1(k), cv2(k), elm2(k));
end
% <<pelda2_vege>>
f2 = figure('Visible', 'off');
subplot(1,2,1); semilogy(mentes, cv1, 'bo', mentes, elm1, 'b-', mentes, cv2, 'rs', mentes, elm2, 'r-', 'LineWidth', 1.2)
grid on; xlabel('események száma, g'); ylabel('variációs együttható')
legend('teljes kiegyenlítődés', 'elmélet', '\omega ~ U(0,1)', 'elmélet', 'Location', 'southwest')
subplot(1,2,2); rng(2026); hold on
for g = [2000 5000 20000]
    cg = jelzoanyag_mc(c0, g, 'veletlen', []);
    [nh, xh] = hist(cg, linspace(0, 0.4, 41));
    plot(xh, nh/N, 'LineWidth', 1.4)
end
grid on; box on; xlabel('c (elemenként)'); ylabel('relatív gyakoriság')
legend('g = 2000', 'g = 5000', 'g = 20000')
abra_mentes(f2, 'ch09_jelzoanyag', [16 7]);

%% 9.3. példa – A + B -> C reakció ütköző elemekben
% <<pelda3>>
rng(2026);
p = struct('N', 1000, 'nu', 0, 'dt', 0.01, 'tmax', 5, 'omegaC', 1);
nulista = [0 1 10 100];
for i = 1:numel(nulista)
    p.nu = nulista(i);
    [t, cA, cC] = reakcio_mc(p);
    fprintf('nu = %3d: t = 5-nél <cC> = %.4f, konverzió = %.1f %%\n', p.nu, cC(end), 100*cC(end)/0.5);
    T{i} = t;  CC{i} = cC;                         %#ok<SAGROW>
end
cCh = 0.5 - 0.5./(1 + 0.5*t);                      % tökéletesen kevert (homogén) rendszer
fprintf('homogén rendszer: <cC> = %.4f (konverzió %.1f %%)\n', cCh(end), 100*cCh(end)/0.5);
% <<pelda3_vege>>
f3 = figure('Visible', 'off'); hold on
for i = 1:numel(nulista), plot(T{i}, CC{i}, 'LineWidth', 1.4); end
plot(t, cCh, 'k--', 'LineWidth', 1.2); grid on; box on
xlabel('t (k c_0 t)'); ylabel('\langle c_C \rangle'); legend('\nu = 0', '\nu = 1', '\nu = 10', '\nu = 100', 'homogén', 'Location', 'northwest')
abra_mentes(f3, 'ch09_reakcio', [10 7]);

%% A feladatok ellenőrző számításai
fprintf('\n--- Feladatok ---\n');
% 9.1. feladat – szükséges mintaszám pi három tizedesjegyéhez (95 %)
pp = pi/4;  Nszuks = (1.96*4*sqrt(pp*(1 - pp))/0.0005)^2;
fprintf('9.1: N = %.3g\n', Nszuks);
% 9.2. feladat – hány esemény kell, hogy CV a kezdeti 1 %-ára csökkenjen?
for om2 = [1 2/3]
    gk = 2*log(0.01)/log(1 - om2/(N - 1));
    fprintf('9.2: E[1-(1-omega)^2] = %.4f: g = %.0f esemény (%.1f ütközés/elem)\n', om2, gk, 2*gk/N);
end
% 9.3. feladat – a kezdeti eloszlás hatása (azonos összmennyiség)
for Mi = [10 100 500]
    rng(2026);  cc = zeros(N, 1);  cc(1:Mi) = 100/Mi;
    [~, cvm] = jelzoanyag_mc(cc, 10000, 'veletlen', 10000);
    fprintf('9.3: M = %3d: kezdeti CV = %.3f, g = 10000 után CV = %.4f\n', Mi, std(cc)/mean(cc), cvm);
end
% 9.4. feladat – az első 5 Halton-pont (2-es és 3-as bázis)
disp('9.4: '); disp(halton(5, [2 3]));
% 9.5. feladat – a termék gyengébb átadódása (omegaC = 0,2), nu = 2
rng(2026);  p.nu = 2;  p.omegaC = 1;  [~, ~, cC1, cv_1] = reakcio_mc(p);
rng(2026);  p.omegaC = 0.2;           [~, ~, cC2, cv_2] = reakcio_mc(p);
fprintf('9.5: omegaC = 1: <cC> = %.4f, CV(cC) = %.3f;  omegaC = 0,2: <cC> = %.4f, CV(cC) = %.3f\n', ...
    cC1(end), std(cv_1(:,3))/mean(cv_1(:,3)), cC2(end), std(cv_2(:,3))/mean(cv_2(:,3)));
