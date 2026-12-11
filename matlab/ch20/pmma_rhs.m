function dy = pmma_rhs(~, y, k, be, tau)
% PMMA_RHS  Gyökös oldószeres polimerizáció momentummodellje, QSSA az élő láncokra.
%   y = [I; M; S; mu0; mu1; mu2] (kmol/m3), idő: h.
%   be, tau (opcionális): betáplált koncentrációk és tartózkodási idő -> folyamatos TKE.
I = y(1);  M = y(2);  S = y(3);
[l0, l1, l2] = pmma_qssa(I, M, S, k);
Ri = 2*k.f*k.d*I;  Tr = k.tm*M + k.ts*S;
dy = [-k.d*I;
      -(k.p + k.tm)*M*l0 - k.ts*S*l0 - Ri;     % növekedés, átadás (az új R1 egy M-et köt), iniciálás
      -k.ts*S*l0;
      Tr*l0 + k.td*l0^2;
      Tr*l1 + k.td*l0*l1;
      Tr*l2 + k.td*l0*l2];
if nargin > 3
    dy = dy + (be - y)/tau;
end
end
