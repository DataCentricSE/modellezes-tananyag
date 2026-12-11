function X = reaktor_konverzio(tatl, tau, phi, rezsim, N)
% REAKTOR_KONVERZIO  Szemcsehalmaz átlagos konverziója folyamatos berendezésben.
%   tatl – átlagos tartózkodási idő, tau – a méretosztályok teljes átalakulási ideje (vektor),
%   phi – a méretosztályok tömeghányada, rezsim – lásd konverzio_szemcse,
%   N – áramlási modell: Inf = dugattyús, 1 = TKE, N > 1: N tagú TKE-kaszkád.
%   1 - X = sum_i phi_i * integrál (1 - X(t, tau_i)) E(t) dt
if isinf(N)
    X = sum(phi.*konverzio_szemcse(tatl*ones(size(tau)), tau, rezsim));
    return
end
E = @(t) t.^(N-1)./(factorial(N-1)*(tatl/N)^N).*exp(-N*t/tatl);
X = 1;
for i = 1:numel(tau)          % a tau_i utáni szakaszon a szemcse már teljesen átalakult
    X = X - phi(i)*integral(@(t) (1 - konverzio_szemcse(t, tau(i), rezsim)).*E(t), 0, tau(i), ...
        'AbsTol', 1e-12, 'RelTol', 1e-10);
end
end
