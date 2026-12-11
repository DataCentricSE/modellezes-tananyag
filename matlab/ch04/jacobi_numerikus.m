function J = jacobi_numerikus(f, y, h)
% JACOBI_NUMERIKUS  Az f(y) vektorfüggvény Jacobi-mátrixa centrális differenciákkal.
%   A linearizált állapottér-modell A mátrixa: A = df/dy a munkapontban.
if nargin < 3, h = 1e-6; end
n = numel(y);  J = zeros(n);
for j = 1:n
    e = zeros(n, 1);  e(j) = h*max(1, abs(y(j)));
    J(:,j) = (f(y + e) - f(y - e))/(2*e(j));
end
end
