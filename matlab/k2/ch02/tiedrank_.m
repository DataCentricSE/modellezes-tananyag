function rk = tiedrank_(x)
% TIEDRANK_  Rangszámok (azonos értékeknél átlagolt rang) – a Spearman-korrelációhoz.
[xs, i] = sort(x(:));  n = numel(x);  r = (1:n).';  rk = zeros(n, 1);
k = 1;
while k <= n
    m = k;  while m < n && xs(m+1) == xs(k), m = m + 1; end
    r(k:m) = (k + m)/2;  k = m + 1;
end
rk(i) = r;
end
