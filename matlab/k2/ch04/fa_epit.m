function T = fa_epit(X, y, maxmely, minlevel)
% FA_EPIT  Regressziós fa (CART) építése rekurzív bináris felosztással, mohó módon.
%   Minden csomópontban azt a (változó, küszöb) párt választja, amely a két ág
%   négyzetes hibaösszegét (SSE) a legjobban csökkenti. Leállás: maxmely mélység,
%   vagy ha egy ágban kevesebb mint minlevel minta maradna.
%   T sorai: [változó, küszöb, bal gyerek, jobb gyerek, becsült érték]; levélnél változó = 0.
T = zeros(1, 5);  verem = {(1:numel(y)).', 0, 1};   % (mintaindexek, mélység, csomópont)
while ~isempty(verem)
    idx = verem{end, 1};  d = verem{end, 2};  k = verem{end, 3};  verem(end, :) = [];
    yk = y(idx);  n = numel(idx);  T(k, 5) = mean(yk);
    if d >= maxmely || n < 2*minlevel, continue; end
    sse0 = sum((yk - mean(yk)).^2);  legjobb = sse0;  jl = 0;
    for j = 1:size(X, 2)
        [xs, o] = sort(X(idx, j));  ys = yk(o);
        c1 = cumsum(ys);  c2 = cumsum(ys.^2);
        p = (minlevel:n - minlevel).';                % a bal ág mérete
        S1l = c1(p);  S2l = c2(p);  S1r = c1(end) - S1l;  S2r = c2(end) - S2l;
        sse = S2l - S1l.^2./p + S2r - S1r.^2./(n - p);
        sse(~(xs(p) < xs(p + 1))) = Inf;              % azonos értékek között nem vágunk
        [s, i] = min(sse);
        if s < legjobb - 1e-12*sse0
            legjobb = s;  jl = j;  pl = p(i);  t = (xs(pl) + xs(pl + 1))/2;
            L = idx(o(1:pl));  R = idx(o(pl + 1:end));
        end
    end
    if jl == 0, continue; end
    kl = size(T, 1) + 1;  kr = kl + 1;  T(kr, :) = 0;
    T(k, 1:4) = [jl, t, kl, kr];
    verem(end + 1, :) = {R, d + 1, kr};  verem(end + 1, :) = {L, d + 1, kl};   %#ok<AGROW>
end
end
