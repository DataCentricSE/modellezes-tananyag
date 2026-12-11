function ys = stac_ragadozo(p)
% STAC_RAGADOZO  A ragadozó–zsákmány kemosztát együttélési stacionárius állapota.
%   mu2(x1) = D  ->  x1;  szubsztrátmérleg -> S;  zsákmány-mérleg -> x2
x1 = p.KX*p.D/(p.mu2max - p.D);
mu1 = @(S) p.mu1max*S./(p.KS + S);
S = fzero(@(S) p.D*(p.Sbe - S) - p.YS*mu1(S)*x1, [1e-9 p.Sbe]);
x2 = (mu1(S) - p.D)*x1/(p.YX*p.D);
ys = [S; x1; x2];
end
