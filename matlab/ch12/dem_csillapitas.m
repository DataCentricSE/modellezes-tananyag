function eta = dem_csillapitas(m, k, e)
% DEM_CSILLAPITAS  A lineáris rugó–csillapító ütközési modell csillapítási tényezője
% a restitúciós együtthatóból:  eta = -2 ln(e) sqrt(m k) / sqrt(pi^2 + ln(e)^2).
%   m: (effektív) tömeg [kg], k: rugóállandó [N/m], e: restitúciós együttható [-].
eta = -2*log(e)*sqrt(m*k)/sqrt(pi^2 + log(e)^2);
end
