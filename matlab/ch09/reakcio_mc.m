function [t, cAk, cCk, c] = reakcio_mc(p)
% REAKCIO_MC  A + B -> C reakció zárt diszperz rendszerben, ütközésekkel.
%   Kezdetben az elemek fele csak A-t, másik fele csak B-t tartalmaz (c0 = 1).
%   dt lépésenként nu*N*dt/2 véletlen elempár ütközik; ütközéskor minden komponens
%   omega hányaddal közelít a pár átlagához (omega ~ U(0,1)); p.omegaC < 1 esetén a
%   termék (C) csak omegaC-szeres mértékben adódik át. Az ütközések között az
%   elemekben szakaszos reakció zajlik (r = k cA cB, k = 1 egységben).
%   p: N, nu (ütközés/elem/időegység), dt, tmax, omegaC.
N = p.N;  ns = round(p.tmax/p.dt);
c = zeros(N, 3);  c(1:N/2, 1) = 1;  c(N/2+1:end, 2) = 1;      % [cA cB cC]
t = (0:ns).'*p.dt;  cAk = zeros(ns+1, 1);  cCk = zeros(ns+1, 1);
cAk(1) = mean(c(:,1));  tar = 0;
for s = 1:ns
    tar = tar + p.nu*N*p.dt/2;  np_ = min(floor(tar), N/2);  tar = tar - np_;
    if np_ > 0
        q = randperm(N, 2*np_);  i1 = q(1:np_);  i2 = q(np_+1:end);
        om = rand(np_, 1)*[1 1 p.omegaC];                  % komponensenkénti átadási hányad
        cm = (c(i1,:) + c(i2,:))/2;
        c(i1,:) = c(i1,:) + om.*(cm - c(i1,:));
        c(i2,:) = c(i2,:) + om.*(cm - c(i2,:));
    end
    a = c(:,1);  b = c(:,2);  d = a - b;                   % reakció dt ideig (analitikusan)
    an = a./(1 + a*p.dt);
    j = abs(d) > 1e-12;
    an(j) = d(j).*a(j)./(a(j) - b(j).*exp(-d(j)*p.dt));
    c(:,3) = c(:,3) + (a - an);  c(:,1) = an;  c(:,2) = an - d;
    cAk(s+1) = mean(c(:,1));  cCk(s+1) = mean(c(:,3));
end
end
