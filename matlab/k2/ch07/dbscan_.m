function [l, mag] = dbscan_(Z, eps, minpts)
% DBSCAN_  Sűrűségalapú klaszterezés. Egy pont magpont (core), ha eps sugarú
%   környezetében (önmagával együtt) legalább minpts pont van; a klaszter az egymásból
%   elérhető magpontok és a hozzájuk tartozó határpontok halmaza; a többi pont zaj (l = 0).
n = size(Z, 1);  D = zeros(n);
for i = 1:n, D(:, i) = sqrt(sum((Z - Z(i, :)).^2, 2)); end
N = cell(n, 1);  for i = 1:n, N{i} = find(D(:, i) <= eps).'; end
mag = cellfun(@numel, N) >= minpts;  l = zeros(n, 1);  c = 0;
for i = 1:n
    if l(i) ~= 0 || ~mag(i), continue; end
    c = c + 1;  l(i) = c;  sor = i;
    while ~isempty(sor)
        j = sor(1);  sor(1) = [];
        if ~mag(j), continue; end
        for m = N{j}
            if l(m) == 0, l(m) = c;  sor(end + 1) = m; end %#ok<AGROW>
        end
    end
end
end
