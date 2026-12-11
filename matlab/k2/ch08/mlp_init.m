function [P, s] = mlp_init(nin, nh, s)
% MLP_INIT  Egy rejtett rétegű, tanh aktivációjú, lineáris kimenetű előrecsatolt háló
%   kezdő súlyai: W1 (nh x nin) ~ N(0, 1/nin), W2 (1 x nh) ~ N(0, 1/nh), torzítások 0.
%   A zajt a determinisztikus Park–Miller + Box–Muller generátor adja (s: állapot).
[z, s] = pm_normal(nh*nin + nh, s);
P.W1 = reshape(z(1:nh*nin), nh, nin)/sqrt(nin);  P.b1 = zeros(nh, 1);
P.W2 = z(nh*nin + 1:end).'/sqrt(nh);  P.b2 = 0;
end
