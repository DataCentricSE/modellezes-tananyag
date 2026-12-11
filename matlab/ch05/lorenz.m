function dx = lorenz(~, x, sigma, r, b)
% LORENZ  A Lorenz-modell jobb oldala (Rayleigh–Bénard-konvekció, 3 módus).
%   x(1): áramlási sebesség, x(2): a fel- és leáramló ágak hőmérséklet-különbsége,
%   x(3): a hőmérséklet-profil eltérése a lineáristól (dimenziótlan mennyiségek).
dx = [sigma*(x(2) - x(1));
      r*x(1) - x(2) - x(1)*x(3);
      -b*x(3) + x(1)*x(2)];
end
