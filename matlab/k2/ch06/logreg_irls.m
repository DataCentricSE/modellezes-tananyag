function b = logreg_irls(A, y, lambda, nit)
% LOGREG_IRLS  Logisztikus regresszió Newton-módszerrel (iteratívan újrasúlyozott
%   legkisebb négyzetek, IRLS). A: n x (m+1) mátrix (első oszlop: 1), y: 0/1 vektor.
%   A tengelymetszet kivételével kis L2-büntetés (lambda) stabilizálja a közel
%   szétválasztható esetet. Célfüggvény: -sum[y ln p + (1-y) ln(1-p)] + lambda/2 |b|^2.
if nargin < 3, lambda = 1e-2; end
if nargin < 4, nit = 25; end
m = size(A, 2);  b = zeros(m, 1);  R = lambda*eye(m);  R(1, 1) = 0;
for it = 1:nit
    p = 1./(1 + exp(-A*b));  W = p.*(1 - p);
    b = b + (A.'*(A.*W) + R)\(A.'*(y - p) - R*b);       % Newton-lépés
end
end
