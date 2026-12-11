function [y, H] = mlp_elore(P, X)
% MLP_ELORE  Előreterjesztés: H = tanh(X W1' + b1'), y = H W2' + b2.  X: n x nin.
H = tanh(X*P.W1.' + P.b1.');
y = H*P.W2.' + P.b2;
end
