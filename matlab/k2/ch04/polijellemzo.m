function [P, E] = polijellemzo(Z, d)
% POLIJELLEMZO  Polinomiális bázisfüggvények: minden z1^e1 * ... * zm^em tag, ahol e1+...+em <= d.
%   P: n x K jellemzőmátrix (az első oszlop a konstans), E: K x m kitevőmátrix.
m = size(Z, 2);  E = zeros(1, m);
for k = 1:d                                     % a k-ad fokú tagok kitevői, lexikografikus sorrendben
    Ek = osszetetel(k, m);  E = [E; Ek];        %#ok<AGROW>
end
P = ones(size(Z, 1), size(E, 1));
for j = 1:size(E, 1)
    for i = 1:m, if E(j, i) > 0, P(:, j) = P(:, j).*Z(:, i).^E(j, i); end, end
end
end

function E = osszetetel(k, m)
% A k összeg felbontásai m nemnegatív egész tagra (csökkenő lexikografikus sorrendben).
if m == 1, E = k; return; end
E = zeros(0, m);
for a = k:-1:0
    R = osszetetel(k - a, m - 1);
    E = [E; a*ones(size(R, 1), 1), R];          %#ok<AGROW>
end
end
