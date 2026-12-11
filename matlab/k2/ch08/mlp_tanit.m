function [P, Jt, Jv, best] = mlp_tanit(P, X, y, Xv, yv, epoch, eta, lambda)
% MLP_TANIT  A háló tanítása hiba-visszaterjesztéssel (backpropagation) és Adam-optimalizálóval,
%   teljes köteggel. Célfüggvény: J = 1/(2n) sum (y_becsült - y)^2 + lambda/(2n) (|W1|^2 + |W2|^2).
%   Korai leállítás: a legkisebb validációs hibájú súlyokat adja vissza (best: az epoch sorszáma);
%   üres Xv esetén nincs korai leállítás, az utolsó epoch súlyait adja vissza.
if nargin < 8, lambda = 0; end
n = size(X, 1);  b1 = 0.9;  b2 = 0.999;  ep = 1e-8;
nev = {'W1', 'b1', 'W2', 'b2'};
for k = 1:4, M.(nev{k}) = 0*P.(nev{k});  V.(nev{k}) = 0*P.(nev{k}); end
Jt = zeros(epoch, 1);  Jv = zeros(epoch, 1);  Jmin = Inf;  Pbest = P;  best = 0;
for t = 1:epoch
    [yh, H] = mlp_elore(P, X);  e = yh - y;                       % előre
    G.W2 = e.'*H/n + lambda*P.W2/n;  G.b2 = mean(e);                % vissza: kimeneti réteg
    dH = (e*P.W2).*(1 - H.^2);                                      % a rejtett réteg hibajele
    G.W1 = dH.'*X/n + lambda*P.W1/n;  G.b1 = mean(dH).';
    for k = 1:4                                                     % Adam-lépés
        q = nev{k};
        M.(q) = b1*M.(q) + (1 - b1)*G.(q);  V.(q) = b2*V.(q) + (1 - b2)*G.(q).^2;
        P.(q) = P.(q) - eta*(M.(q)/(1 - b1^t))./(sqrt(V.(q)/(1 - b2^t)) + ep);
    end
    Jt(t) = sqrt(mean((mlp_elore(P, X) - y).^2));
    if ~isempty(Xv)
        Jv(t) = sqrt(mean((mlp_elore(P, Xv) - yv).^2));
        if Jv(t) < Jmin, Jmin = Jv(t);  Pbest = P;  best = t; end
    end
end
if ~isempty(Xv), P = Pbest; else, best = epoch; end
end
