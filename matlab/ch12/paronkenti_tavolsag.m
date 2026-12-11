function d = paronkenti_tavolsag(p)
% PARONKENTI_TAVOLSAG  Az összes részecskepár középpontjának távolsága (sorvektor).
%   p: 2 x N (vagy 3 x N) pozíciómátrix. (A Statistics Toolbox pdist függvénye nélkül.)
N = size(p, 2);  d = zeros(1, N*(N-1)/2);  k = 0;
for i = 1:N-1
    dd = sqrt(sum((p(:, i+1:N) - p(:, i)).^2, 1));
    d(k+1:k+numel(dd)) = dd;  k = k + numel(dd);
end
end
