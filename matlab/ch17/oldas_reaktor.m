function dy = oldas_reaktor(t, y, p, N)
% OLDAS_REAKTOR  Szakaszos szilárd–folyadék reaktor: oldódás (karakterisztikák) + reakció + hőmérleg.
%   y = [r_1..r_n; cA; cB; cC; T; TH],  N – a méretosztályok szemcseszáma (állandó).
%   Az r_i sugarú osztály a populációs mérleg egy karakterisztikája: dr_i/dt = v_r(r_i, t).
n = numel(N);  r = y(1:n);  cA = y(n+1);  cB = y(n+2);  T = y(n+4);  TH = y(n+5);
el = r > p.l0;                                    % még nem oldódott fel
cs = p.cs_ref*exp(-p.dHold/p.R*(1/T - 1/p.Tref));  % oldhatóság (van 't Hoff)
k = p.k_ref*exp(-p.E/p.R*(1/T - 1/p.Tref));
beta = atadasi_tenyezo_szemcse(max(r, p.l0), p);
vr = -beta*p.M*(cs - cA)/p.rhosz.*el;             % dr/dt
Rold = sum(N.*4*pi.*r.^2.*beta.*el)*(cs - cA);    % oldódási sebesség [mol/s]
rr = k*cA*cB;                                     % reakciósebesség [mol/(m3 s)]
mS = p.rhosz*4/3*pi*sum(N.*r.^3.*el);             % szilárd tömeg [kg]
hokap = p.VF*p.rhoF*p.cpF + mS*p.cpS;
dT = (p.UA*(TH - T) + p.VF*rr*(-p.dHR) - Rold*p.dHold)/hokap;
dTH = (p.BH*p.rhoF*p.cpF*(p.TH0 - TH) + p.UA*(T - TH))/(p.VK*p.rhoF*p.cpF);
dy = [vr; Rold/p.VF - rr; -rr; rr; dT; dTH];
end
