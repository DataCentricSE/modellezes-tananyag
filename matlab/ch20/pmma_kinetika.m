function k = pmma_kinetika(T)
% PMMA_KINETIKA  A metil-metakrilát gyökös polimerizációjának sebességi együtthatói (Aspen-gyakorlat adatai).
%   T [K]. Egységek: kmol, m3, h.  k = A exp(-E/(R T)), E cal/mol-ban, R = 1.987 cal/(mol K).
%   1 iniciátorbomlás (AIBN), 2 láncindítás, 3 láncnövekedés, 4 láncátadás monomerre,
%   5 láncátadás oldószerre, 6 lánczáródás diszproporcionálódással.
A = [4.51e17 1.7712e9 1.7712e9 2.58372e13 1.68228e12 3.528e11];
E = [29330.27611 4356.549154 4356.549154 17944.49221 15692.17541 701.4903984];
kk = A.*exp(-E/(1.987*T));
k.d = kk(1);  k.i = kk(2);  k.p = kk(3);  k.tm = kk(4);  k.ts = kk(5);  k.td = kk(6);
k.f = 0.5;                                     % iniciátor-hatásfok
end
