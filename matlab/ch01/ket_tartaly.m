function [A, B] = ket_tartaly(p)
% KET_TARTALY  Két sorba kötött, gravitációs kifolyású tartály lineáris
% állapottér-modellje: dx/dt = A*x + B*u, x = [h1; h2] (m), u = q_be (m3/s).
%   p.A1, p.A2 – keresztmetszetek (m2);  p.R1, p.R2 – kifolyási ellenállások (s/m2)
A = [-1/(p.A1*p.R1)          0;
      1/(p.A2*p.R1)  -1/(p.A2*p.R2)];
B = [1/p.A1; 0];
end
