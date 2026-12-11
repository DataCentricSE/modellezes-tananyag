function dy = reszecske_drag(~, y, s)
% RESZECSKE_DRAG  Egyetlen gömb mozgása függőleges gázáramban (egyirányú csatolás).
%   y = [z; vz]; dvz/dt = Fd/m - g (1 - rho_g/rho_p),
%   Fd = 1/2 C_D rho_g A |u - v| (u - v), C_D a Schiller–Naumann-összefüggésből.
%   s: d [m], rhop, rhog [kg/m3], mu [Pa s], u (gázsebesség) [m/s].
vr = s.u - y(2);
Re = max(s.rhog*abs(vr)*s.d/s.mu, 1e-12);
CD = 24/Re*(1 + 0.15*Re^0.687)*(Re < 1000) + 0.44*(Re >= 1000);
m = s.rhop*pi*s.d^3/6;  A = pi*s.d^2/4;
dy = [y(2); 0.5*CD*s.rhog*A*abs(vr)*vr/m - 9.81*(1 - s.rhog/s.rhop)];
end
