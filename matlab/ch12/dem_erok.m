function F = dem_erok(p, v, s)
% DEM_EROK  Normál irányú ütközési erők (lineáris rugó + csillapító) síkbeli DEM-ben.
%   p, v: 2 x N mátrix (x és z koordináta / sebesség), s: struct R, k, eta, fal
%   (fal = [xmin xmax zmin]: bal, jobb és alsó fal). A fallal való ütközést
%   tükörrészecskével kezeljük: a fal mögé képzelt, álló részecske.
%   Részecske–részecske ütközésnél azonos tömegű részecskék esetén az effektív tömeg
%   m/2, ezért s.eta_pp a részecskepárra, s.eta a falra vonatkozó csillapítás.
N = size(p, 2);  F = zeros(2, N);  R = s.R;
% falak: [normálvektor, átfedés]
falak = {[-1; 0], @(q) R - (q(1,:) - s.fal(1));      % bal fal
         [ 1; 0], @(q) R - (s.fal(2) - q(1,:));      % jobb fal
         [ 0;-1], @(q) R - (q(2,:) - s.fal(3))};     % alsó fal
for w = 1:3
    n = falak{w,1};  delta = falak{w,2}(p);
    j = delta > 0;
    if any(j)
        vn = n.'*v(:, j);                            % relatív sebesség normálkomponense (a fal áll)
        F(:, j) = F(:, j) - n*(s.k*delta(j) + s.eta*vn);
    end
end
% részecske–részecske ütközések (minden pár egyszer)
dx = p(1,:).' - p(1,:);  dz = p(2,:).' - p(2,:);
d = sqrt(dx.^2 + dz.^2);  d(1:N+1:end) = Inf;
[I, J] = find(triu(d < 2*R));
for q = 1:numel(I)
    i = I(q);  jj = J(q);
    n = (p(:, jj) - p(:, i))/d(i, jj);              % i-ből j felé mutató egységvektor
    delta = 2*R - d(i, jj);
    vn = n.'*(v(:, i) - v(:, jj));
    f = -n*(s.k*delta + s.eta_pp*vn);                % az i-re ható erő
    F(:, i) = F(:, i) + f;  F(:, jj) = F(:, jj) - f;
end
end
