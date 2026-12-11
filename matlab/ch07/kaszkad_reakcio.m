function dc = kaszkad_reakcio(~, c, p)
% KASZKAD_REAKCIO  N tartályos kaszkád másodrendű reakcióval (r = k c^2).
%   p: struct B [m3/h], V [m3] (egy tartályé), k [m3/(kmol h)], cbe [kmol/m3].
cin = [p.cbe; c(1:end-1)];
dc = p.B/p.V*(cin - c) - p.k*c.^2;
end
