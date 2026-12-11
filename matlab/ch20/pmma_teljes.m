function dy = pmma_teljes(~, y, k)
% PMMA_TELJES  A momentummodell QSSA nélkül: y = [I; M; S; l0; l1; l2; mu0; mu1; mu2].
I = y(1);  M = y(2);  S = y(3);  l0 = y(4);  l1 = y(5);  l2 = y(6);
Ri = 2*k.f*k.d*I;  Tr = k.tm*M + k.ts*S;
dy = [-k.d*I;
      -(k.p + k.tm)*M*l0 - k.ts*S*l0 - Ri;
      -k.ts*S*l0;
      Ri - k.td*l0^2;
      Ri + k.p*M*l0 + Tr*(l0 - l1) - k.td*l0*l1;
      Ri + k.p*M*(2*l1 + l0) + Tr*(l0 - l2) - k.td*l0*l2;
      Tr*l0 + k.td*l0^2;
      Tr*l1 + k.td*l0*l1;
      Tr*l2 + k.td*l0*l2];
end
