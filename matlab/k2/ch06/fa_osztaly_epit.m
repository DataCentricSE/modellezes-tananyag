function T = fa_osztaly_epit(X, y, C, maxmely, minlevel)
% FA_OSZTALY_EPIT  Osztályozó fa (CART) a Gini-index csökkentésével, mohó bináris felosztással.
%   y: osztálycímkék 1..C. T sorai: [változó, küszöb, bal, jobb, osztály]; levélnél változó = 0.
%   A levél a többségi osztályt kapja (holtversenynél a kisebb sorszámút).
T = zeros(1, 5);  verem = {(1:numel(y)).', 0, 1};
while ~isempty(verem)
    idx = verem{end, 1};  d = verem{end, 2};  k = verem{end, 3};  verem(end, :) = [];
    yk = y(idx);  n = numel(idx);  cnt = accumarray(yk, 1, [C 1]);
    [~, T(k, 5)] = max(cnt);
    G0 = n*(1 - sum((cnt/n).^2));                         % a csomópont súlyozott Gini-indexe
    if d >= maxmely || n < 2*minlevel || max(cnt) == n, continue; end
    legjobb = G0;  jl = 0;
    for j = 1:size(X, 2)
        [xs, o] = sort(X(idx, j));  Y1 = zeros(n, C);  Y1(sub2ind([n C], (1:n).', yk(o))) = 1;
        cl = cumsum(Y1);  p = (minlevel:n - minlevel).';
        L = cl(p, :);  R = cl(end, :) - L;
        G = p.*(1 - sum((L./p).^2, 2)) + (n - p).*(1 - sum((R./(n - p)).^2, 2));
        G(~(xs(p) < xs(p + 1))) = Inf;
        [g, i] = min(G);
        if g < legjobb - 1e-12*max(G0, 1)
            legjobb = g;  jl = j;  pl = p(i);  t = (xs(pl) + xs(pl + 1))/2;
            Li = idx(o(1:pl));  Ri = idx(o(pl + 1:end));
        end
    end
    if jl == 0, continue; end
    kl = size(T, 1) + 1;  kr = kl + 1;  T(kr, :) = 0;  T(k, 1:4) = [jl, t, kl, kr];
    verem(end + 1, :) = {Ri, d + 1, kr};  verem(end + 1, :) = {Li, d + 1, kl};   %#ok<AGROW>
end
end
