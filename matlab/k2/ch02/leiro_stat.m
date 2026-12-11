function T = leiro_stat(X, nevek)
% LEIRO_STAT  Egyváltozós leíró statisztika oszloponként (Statistics Toolbox nélkül is fut).
%   Kvantilisek: p_i = (i - 0.5)/n szerinti lineáris interpoláció (a MATLAB prctile definíciója).
n = size(X, 1);  Xs = sort(X);  p = ((1:n).' - 0.5)/n;
q = @(pp) interp1(p, Xs, pp, 'linear', 'extrap');
m = mean(X);  s = std(X);
g1 = mean((X - m).^3)./mean((X - m).^2).^1.5;        % ferdeség (torzított becslés, mint a skewness)
Q = q([0.25; 0.5; 0.75]);                           % 3 x k (oszlopvektor bemenetnél is)
T = table(m.', median(X).', s.', 100*(s./m).', g1.', min(X).', Q(1, :).', Q(3, :).', max(X).', ...
    'VariableNames', {'atlag', 'median', 'szoras', 'CV_szazalek', 'ferdeseg', 'min', 'Q1', 'Q3', 'max'}, ...
    'RowNames', nevek);
end
