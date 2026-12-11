function A = rendszermatrix(k)
% RENDSZERMATRIX  A részletes modell dc/dt = A*c alakú rendszermátrixa.
A = [-(k(1)+k(3))  k(2)  0;
       k(1)       -k(2)  0;
       k(3)         0    0];
end
