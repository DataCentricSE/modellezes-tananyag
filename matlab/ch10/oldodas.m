function dr = oldodas(~, r, p)
% OLDODAS  Gömb alakú, azonos méretű szemcsék oldódása szakaszos keverős tartályban.
%   dr/dt = -k*M*(c* - c)/rho,  c = (m0 - Nsz*rho*4/3*pi*r^3)/(M*V)
%   p: k [m/s], M [kg/mol], rho [kg/m3], cs (telítési konc.) [mol/m3], V [m3],
%      m0 (a szilárd anyag kezdeti tömege) [kg], Nsz (a szemcsék száma).
r = max(r, 0);
c = (p.m0 - p.Nsz*p.rho*4/3*pi*r^3)/(p.M*p.V);
dr = -p.k*p.M*(p.cs - c)/p.rho;
end
