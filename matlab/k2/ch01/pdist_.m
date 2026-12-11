function d = pdist_(X)
% PDIST_  Páronkénti euklideszi távolságok (a Statistics Toolbox pdist függvénye nélkül).
n = size(X, 1);  d = [];
for i = 1:n-1
    d = [d; sqrt(sum((X(i+1:end, :) - X(i, :)).^2, 2))]; %#ok<AGROW>
end
end
