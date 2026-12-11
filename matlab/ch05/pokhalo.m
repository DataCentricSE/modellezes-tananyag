function pokhalo(g, n, tartomany)
% POKHALO  Pókhálódiagram (cobweb) egy n(k+1) = g(n(k)) leképezéshez.
%   g – függvényleíró, n – az iteráció sorozata, tartomany – [min max].
x = linspace(tartomany(1), tartomany(2), 300);
plot(x, g(x), 'b', 'LineWidth', 1.4); hold on
plot(tartomany, tartomany, 'k--')
px = reshape([n(1:end-1).'; n(1:end-1).'], 1, []);
py = reshape([n(1:end-1).'; n(2:end).'], 1, []);  py = [0 py(2:end)];
plot(px, py, 'r', 'LineWidth', 0.8); grid on
xlim(tartomany); ylim(tartomany); xlabel('n_k'); ylabel('n_{k+1}')
end
