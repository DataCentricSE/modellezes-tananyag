function c = rm1_gyors(t, k, c0)
% RM1_GYORS  Gyors redukált modell: cD ~ 0, cB + cC = c0, B <-> C egyensúlyra áll.
if nargin < 3, c0 = 1; end
cC = c0*k(1)/(k(1)+k(2))*(1 - exp(-(k(1)+k(2))*t));
c = [c0 - cC; cC; zeros(size(t))];
end
