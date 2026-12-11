function dy = keverotartaly(~, y, p)
% KEVEROTARTALY  Tökéletesen kevert tartály változó térfogattal.
%   y = [V; m]: folyadéktérfogat (m3) és oldottanyag-tömeg (kg)
%   p.qbe, p.qki – be- és kifolyó térfogatáram (m3/s), p.cbe – betáplált koncentráció (kg/m3)
V = y(1);  m = y(2);
c = m/V;                                  % tökéletes keveredés: a kifolyó koncentrációja = c
dy = [p.qbe - p.qki;                      % teljes tömegmérleg (állandó sűrűség)
      p.qbe*p.cbe - p.qki*c];             % komponensmérleg
end
