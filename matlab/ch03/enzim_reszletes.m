function dy = enzim_reszletes(~, y, p)
% ENZIM_RESZLETES  E + S <-> ES -> E + P részletes modellje.
%   y = [cS; cES];  cE = cE0 - cES,  cP = cS0 - cS - cES.
r1 = p.k1*y(1)*(p.cE0 - y(2));
dy = [-r1 + p.k2*y(2);
       r1 - (p.k2 + p.k3)*y(2)];
end
