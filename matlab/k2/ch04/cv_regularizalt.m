function [rmse, W] = cv_regularizalt(X, y, lambdak, modszer, nfold)
% CV_REGULARIZALT  Blokkos k-szoros keresztvalidáció ridge- vagy LASSO-regresszióhoz.
%   Az idősor jellegű adatokat egymást követő blokkokra bontja (nem keveri), a
%   standardizálást minden hajtásban csak a tanító részből számítja.
%   rmse: CV-hiba lambdánként; W: az együtthatók a teljes adaton (standardizált skálán).
n = numel(y);  f = floor((0:n - 1).'*nfold/n) + 1;  sse = zeros(numel(lambdak), 1);
for h = 1:nfold
    t = f ~= h;  v = f == h;
    mu = mean(X(t, :));  sd = std(X(t, :));  Zt = (X(t, :) - mu)./sd;  Zv = (X(v, :) - mu)./sd;
    w = [];
    for i = 1:numel(lambdak)
        if strcmp(modszer, 'ridge'), [w, w0] = ridge_illeszt(Zt, y(t), lambdak(i));
        else, w0 = mean(y(t));  w = lasso_cd(Zt, y(t) - w0, lambdak(i), w); end
        sse(i) = sse(i) + sum((y(v) - w0 - Zv*w).^2);
    end
end
rmse = sqrt(sse/n);
mu = mean(X);  sd = std(X);  Z = (X - mu)./sd;  W = zeros(size(X, 2), numel(lambdak));  w = [];
for i = 1:numel(lambdak)
    if strcmp(modszer, 'ridge'), w = ridge_illeszt(Z, y, lambdak(i));
    else, w = lasso_cd(Z, y - mean(y), lambdak(i), w); end
    W(:, i) = w;
end
end
