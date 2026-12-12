function [rmse, W, se] = cv_regularizalt(X, y, lambdak, modszer, nfold)
% CV_REGULARIZALT  Blokkos k-szoros keresztvalidáció ridge- vagy LASSO-regresszióhoz.
%   Az idősor jellegű adatokat egymást követő blokkokra bontja (nem keveri), a
%   standardizálást minden hajtásban csak a tanító részből számítja.
%   modszer: 'ridge', 'lasso' vagy 'relax' (LASSO-val kiválasztott változók, majd
%   ezekkel közönséges legkisebb négyzetes illesztés – relaxed LASSO).
%   rmse: CV-hiba lambdánként; W: az együtthatók a teljes adaton (standardizált skálán;
%   'relax' esetén a LASSO együtthatói); se: a CV-MSE standard hibája (a hajtások
%   MSE-értékeinek szórása / gyök(nfold)) az „egy standard hiba” szabályhoz.
n = numel(y);  f = floor((0:n - 1).'*nfold/n) + 1;  sse = zeros(numel(lambdak), nfold);  nv = zeros(1, nfold);
for h = 1:nfold
    t = f ~= h;  v = f == h;  nv(h) = sum(v);
    mu = mean(X(t, :));  sd = std(X(t, :));  Zt = (X(t, :) - mu)./sd;  Zv = (X(v, :) - mu)./sd;
    w = [];
    for i = 1:numel(lambdak)
        if strcmp(modszer, 'ridge')
            [w, w0] = ridge_illeszt(Zt, y(t), lambdak(i));  yh = w0 + Zv*w;
        else
            w0 = mean(y(t));  w = lasso_cd(Zt, y(t) - w0, lambdak(i), w);  yh = w0 + Zv*w;
            if strcmp(modszer, 'relax') && any(w ~= 0)
                S = w ~= 0;  b = [ones(sum(t), 1) Zt(:, S)]\y(t);  yh = [ones(nv(h), 1) Zv(:, S)]*b;
            end
        end
        sse(i, h) = sum((y(v) - yh).^2);
    end
end
rmse = sqrt(sum(sse, 2)/n);  se = std(sse./nv, 0, 2)/sqrt(nfold);
mu = mean(X);  sd = std(X);  Z = (X - mu)./sd;  W = zeros(size(X, 2), numel(lambdak));  w = [];
for i = 1:numel(lambdak)
    if strcmp(modszer, 'ridge'), w = ridge_illeszt(Z, y, lambdak(i));
    else, w = lasso_cd(Z, y - mean(y), lambdak(i), w); end
    W(:, i) = w;
end
end
