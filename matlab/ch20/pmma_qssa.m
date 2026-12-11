function [l0, l1, l2] = pmma_qssa(I, M, S, k)
% PMMA_QSSA  Az élő láncok momentumai kvázistacionárius közelítéssel (QSSA).
Ri = 2*k.f*k.d*max(I, 0);                      % gyökképződés sebessége
l0 = sqrt(Ri/k.td);
Tr = k.tm*M + k.ts*S;                          % láncátadás pszeudo-elsőrendű együtthatója
l1 = (Ri + k.p*M*l0 + Tr*l0)/(Tr + k.td*l0);
l2 = (Ri + k.p*M*(2*l1 + l0) + Tr*l0)/(Tr + k.td*l0);
end
