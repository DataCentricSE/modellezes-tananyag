function m = regr_metrika(y, yh, K)
% REGR_METRIKA  Regressziós jóságmutatók: R2, korrigált R2, MAE, MSE, RMSE.
%   K: a becsült együtthatók száma a konstanssal együtt (a korrigált R2-höz; elhagyható).
e = y - yh;  n = numel(y);
m.SSE = sum(e.^2);  m.SST = sum((y - mean(y)).^2);
m.R2 = 1 - m.SSE/m.SST;
if nargin > 2, m.R2korr = 1 - (1 - m.R2)*(n - 1)/(n - K); else, m.R2korr = NaN; end
m.MAE = mean(abs(e));  m.MSE = mean(e.^2);  m.RMSE = sqrt(m.MSE);
end
