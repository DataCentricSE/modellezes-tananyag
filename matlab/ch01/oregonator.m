function dy = oregonator(~, y)
% OREGONATOR  A Belouszov–Zsabotyinszkij-reakció oregonátor modellje
% (Field–Noyes; dimenziótlan alak, Hairer–Wanner OREGO paraméterei).
dy = [77.27*(y(2) + y(1)*(1 - 8.375e-6*y(1) - y(2)));
      (y(3) - (1 + y(1))*y(2))/77.27;
      0.161*(y(1) - y(3))];
end
