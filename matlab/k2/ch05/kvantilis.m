function q = kvantilis(x, p)
% KVANTILIS  Empirikus p-kvantilis a p_i = (i - 0,5)/n definícióval (mint a prctile).
n = numel(x);  q = interp1(((1:n).' - 0.5)/n, sort(x(:)), p, 'linear', 'extrap');
end
