function dn = smoluchowski(~, n, beta)
% SMOLUCHOWSKI  Diszkrét aggregációs populációs mérleg állandó magfüggvénnyel.
%   dn_k/dt = beta/2 * sum_{i+j=k} n_i n_j - beta * n_k * sum_j n_j,  k = 1..K
%   (k: az aggregátumban lévő elemi részecskék száma).
K = numel(n);
kepz = conv(n, n);                                % kepz(m) = sum_{i+j=m+1} n_i n_j
dn = beta/2*[0; kepz(1:K-1)] - beta*n*sum(n);
end
