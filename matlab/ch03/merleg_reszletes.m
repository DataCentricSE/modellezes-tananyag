function dcdt = merleg_reszletes(~, c, k)
% MERLEG_RESZLETES  A B<->C, B->D rendszer komponensmérlegei (részletes modell, M).
%   c = [cB; cC; cD] mol/l,  k = [k1 k2 k3] 1/s.
r1 = k(1)*c(1);   % B -> C
r2 = k(2)*c(2);   % C -> B
r3 = k(3)*c(1);   % B -> D
dcdt = [-r1 + r2 - r3;    % R_B
         r1 - r2;         % R_C
         r3];             % R_D
end
