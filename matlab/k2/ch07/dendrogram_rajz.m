function sorrend = dendrogram_rajz(L, nevek)
% DENDROGRAM_RAJZ  Dendrogram rajzolása az összevonási listából (Toolbox nélkül).
n = size(L, 1) + 1;  x = zeros(1, 2*n - 1);  h = zeros(1, 2*n - 1);
sorrend = levelek(L, n, 2*n - 1);  x(sorrend) = 1:n;
for s = 1:n - 1
    i = L(s, 1);  j = L(s, 2);  u = n + s;  h(u) = L(s, 3);  x(u) = (x(i) + x(j))/2;
    plot([x(i) x(i) x(j) x(j)], [h(i) h(u) h(u) h(j)], 'b-'); hold on
end
set(gca, 'XTick', 1:n, 'XTickLabel', nevek(sorrend), 'XTickLabelRotation', 90, 'FontSize', 6);  xlim([0 n + 1])
end

function o = levelek(L, n, u)
% A u csomópont alatti levelek balról jobbra.
if u <= n, o = u; else, o = [levelek(L, n, L(u - n, 1)), levelek(L, n, L(u - n, 2))]; end
end
