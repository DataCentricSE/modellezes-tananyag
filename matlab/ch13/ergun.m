function dpL = ergun(U, eps_, d, mu, rhog)
% ERGUN  Töltött ágy fajlagos nyomásesése [Pa/m] az Ergun-egyenlettel.
%   U: látszólagos (üres keresztmetszetre számított) gázsebesség [m/s], eps_: porozitás,
%   d: szemcseátmérő [m], mu: dinamikai viszkozitás [Pa s], rhog: gázsűrűség [kg/m3].
dpL = 150*(1 - eps_).^2.*mu.*U./(eps_.^3*d^2) + 1.75*(1 - eps_).*rhog.*U.^2./(eps_.^3*d);
end
