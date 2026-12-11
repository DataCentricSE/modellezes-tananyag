function dy = kemosztat(~, y, p)
% KEMOSZTAT  Folyamatos, tökéletesen kevert bioreaktor (kemosztát) modellje.
%   y = [X; S]: biomassza és szubsztrát (g/l)
%   p.mu  – fajlagos növekedési sebesség függvénye, mu(S) (1/h)
%   p.D   – hígítási sebesség B/V (1/h), p.Sbe – betáplált szubsztrát (g/l)
%   p.Y   – hozam (g biomassza / g szubsztrát)
X = y(1);  S = y(2);  mu = p.mu(S);
dy = [(mu - p.D)*X;                       % biomassza-mérleg (X_be = 0)
      p.D*(p.Sbe - S) - mu*X/p.Y];        % szubsztrátmérleg
end
