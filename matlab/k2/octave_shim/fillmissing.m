function y = fillmissing(y, mod)
% FILLMISSING  Egyszerű pótlás Octave-hoz (a CI-ellenőrzéshez): 'previous', 'next', 'linear'.
i = find(~isnan(y)); m = isnan(y);
switch mod
  case 'previous'
    for k = 2:numel(y), if isnan(y(k)), y(k) = y(k-1); end, end
  case 'next'
    for k = numel(y)-1:-1:1, if isnan(y(k)), y(k) = y(k+1); end, end
  case 'linear'
    y(m) = interp1(i, y(i), find(m), 'linear', 'extrap');
end
end
