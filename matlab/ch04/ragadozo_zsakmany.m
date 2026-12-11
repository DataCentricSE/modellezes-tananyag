function dy = ragadozo_zsakmany(~, y, p)
% RAGADOZO_ZSAKMANY  Szubsztrát (S) – zsákmány (x1) – ragadozó (x2) kemosztátban.
%   S + X1 -> X1 + dX1,   X1 + X2 -> X2 + dX2
S = y(1);  x1 = y(2);  x2 = y(3);
mu1 = p.mu1max*S/(p.KS + S);              % a zsákmány növekedési sebessége
mu2 = p.mu2max*x1/(p.KX + x1);            % a ragadozó növekedési sebessége
dy = [p.D*(p.Sbe - S) - p.YS*mu1*x1;
      -p.D*x1 + mu1*x1 - p.YX*mu2*x2;
      -p.D*x2 + mu2*x2];
end
