function E = kaszkad_E(t, N, tau)
% KASZKAD_E  N egyforma tökéletesen kevert tartályból álló kaszkád
% tartózkodásiidő-sűrűségfüggvénye (N nem egész is lehet: gamma-eloszlás).
%   tau: a teljes átlagos tartózkodási idő, tau_i = tau/N.
ti = tau/N;
E = exp((N - 1)*log(max(t, realmin)) - gammaln(N) - N*log(ti) - t/ti);
if N == 1, E(t == 0) = 1/ti; end
end
