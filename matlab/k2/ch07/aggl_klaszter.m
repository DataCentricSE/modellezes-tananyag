function L = aggl_klaszter(D, modszer)
% AGGL_KLASZTER  Agglomeratív (alulról felfelé építkező) hierarchikus klaszterezés.
%   D: n x n távolságmátrix; modszer: 'single', 'complete' vagy 'average'.
%   L: (n-1) x 3 összevonási lista [i, j, magasság], ahol az új klaszter sorszáma n + lépés
%   (mint a MATLAB linkage függvényében). Holtversenynél a lexikografikusan kisebb pár.
n = size(D, 1);  aktiv = 1:n;  meret = ones(1, 2*n - 1);  L = zeros(n - 1, 3);
DD = Inf(2*n - 1);  DD(1:n, 1:n) = D;  DD(1:2*n:end) = Inf;
for k = 1:n - 1
    best = Inf;  bi = 0;  bj = 0;
    for a = 1:numel(aktiv)
        for b = a + 1:numel(aktiv)
            d = DD(aktiv(a), aktiv(b));
            if d < best, best = d;  bi = aktiv(a);  bj = aktiv(b); end
        end
    end
    uj = n + k;  L(k, :) = [bi, bj, best];
    aktiv(aktiv == bi | aktiv == bj) = [];
    for m = aktiv
        switch modszer
            case 'single', d = min(DD(bi, m), DD(bj, m));
            case 'complete', d = max(DD(bi, m), DD(bj, m));
            otherwise, d = (meret(bi)*DD(bi, m) + meret(bj)*DD(bj, m))/(meret(bi) + meret(bj));
        end
        DD(uj, m) = d;  DD(m, uj) = d;
    end
    meret(uj) = meret(bi) + meret(bj);  aktiv = [aktiv, uj];   %#ok<AGROW>
end
end
