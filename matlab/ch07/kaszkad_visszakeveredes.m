function dc = kaszkad_visszakeveredes(~, c, p)
% KASZKAD_VISSZAKEVEREDES  Kételemű kaszkád alfa*B visszakeverő árammal.
%   p: struct B [m3/h], V1, V2 [m3], alfa [-], cbe [kmol/m3].
dc = [p.B/p.V1*(p.cbe + p.alfa*c(2)) - p.B*(1 + p.alfa)/p.V1*c(1);
      p.B*(1 + p.alfa)/p.V2*c(1) - p.B*(1 + p.alfa)/p.V2*c(2)];
end
