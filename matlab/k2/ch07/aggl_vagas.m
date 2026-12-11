function c = aggl_vagas(L, k)
% AGGL_VAGAS  A dendrogram vágása k klaszterre: az első n - k összevonást hajtjuk végre.
%   A klaszterek sorszáma a legkisebb tagjuk szerinti sorrendben 1..k.
n = size(L, 1) + 1;  tag = num2cell(1:2*n - 1);
for s = 1:n - k, tag{n + s} = [tag{L(s, 1)}, tag{L(s, 2)}];  tag{L(s, 1)} = [];  tag{L(s, 2)} = []; end
cs = tag(~cellfun(@isempty, tag));  m = cellfun(@min, cs);  [~, o] = sort(m);  c = zeros(n, 1);
for i = 1:k, c(cs{o(i)}) = i; end
end
