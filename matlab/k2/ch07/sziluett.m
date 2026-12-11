function s = sziluett(Z, l)
% SZILUETT  Átlagos sziluett-érték: s_i = (b_i - a_i)/max(a_i, b_i), ahol a_i a saját
%   klaszter pontjaitól, b_i a legközelebbi másik klaszter pontjaitól vett átlagos távolság.
n = size(Z, 1);  D = zeros(n);
for i = 1:n, D(:, i) = sqrt(sum((Z - Z(i, :)).^2, 2)); end
K = max(l);  si = zeros(n, 1);
for i = 1:n
    sajat = l == l(i);  ns = sum(sajat);
    if ns == 1, si(i) = 0; continue; end
    a = sum(D(i, sajat))/(ns - 1);  b = Inf;
    for c = 1:K, if c ~= l(i) && any(l == c), b = min(b, mean(D(i, l == c))); end, end
    si(i) = (b - a)/max(a, b);
end
s = mean(si);
end
