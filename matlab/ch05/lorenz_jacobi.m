function A = lorenz_jacobi(x, sigma, r, b)
% LORENZ_JACOBI  A Lorenz-modell Jacobi-mátrixa az x pontban (analitikusan).
A = [-sigma,     sigma,  0;
     r - x(3),  -1,     -x(1);
     x(2),       x(1),  -b];
end
