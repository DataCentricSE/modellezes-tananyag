function dy = michaelis_menten(~, y, p)
% MICHAELIS_MENTEN  Lassú redukált modell (RM2): dcS/dt = -vmax*cS/(KM + cS).
KM = (p.k2 + p.k3)/p.k1;
dy = -p.k3*p.cE0*y(1)/(KM + y(1));
end
