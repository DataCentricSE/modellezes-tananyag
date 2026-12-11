function [x, rho, v, p, t] = maccormack_1d(s)
% MACCORMACK_1D  Egydimenziós összenyomható (Euler-) áramlás csőben, MacCormack-sémával.
%   Konzervatív változók: U1 = rho, U2 = rho*v, U3 = E = p/(gamma-1) + rho*v^2/2.
%   Peremfeltételek: belépés – rögzített sűrűség és sebesség, a nyomás extrapolált;
%   kilépés – rögzített nyomás, a többi extrapolált. Kezdetben a gáz nyugalomban van.
%   s: N (cellák), dx [m], rho0 [kg/m3], p0 [Pa], vbe [m/s], gamma, CFL, nlepes.
N = s.N;  g = s.gamma;
U1 = s.rho0*ones(1, N);  U2 = zeros(1, N);  U4 = s.p0*ones(1, N);   % U4: nyomás
U3 = U4/(g - 1) + U2.^2./(2*U1);
[U1, U2, U3, U4] = peremek(U1, U2, U3, U4, s);
t = 0;
for k = 1:s.nlepes
    dt = s.CFL*s.dx/max(abs(U2./U1) + sqrt(g*U4./U1));          % CFL-feltétel
    t = t + dt;
    F = @(U1, U2, U3, U4) [U2; U2.^2./U1 + U4; U2./U1.*(U3 + U4)];  % fluxusvektor
    Fk = F(U1, U2, U3, U4);
    % prediktor: hátrafelé vett differencia
    i = 2:N-1;
    Up = [U1; U2; U3];
    Up(:, i) = Up(:, i) - dt/s.dx*(Fk(:, i) - Fk(:, i-1));
    U4p = (g - 1)*(Up(3,:) - Up(2,:).^2./(2*Up(1,:)));
    [Up(1,:), Up(2,:), Up(3,:), U4p] = peremek(Up(1,:), Up(2,:), Up(3,:), U4p, s);
    Fp = F(Up(1,:), Up(2,:), Up(3,:), U4p);
    % korrektor: előrefelé vett differencia, a két becslés átlaga
    Un = [U1; U2; U3];
    Un(:, i) = 0.5*(Un(:, i) + Up(:, i)) - 0.5*dt/s.dx*(Fp(:, i+1) - Fp(:, i));
    U1 = Un(1,:);  U2 = Un(2,:);  U3 = Un(3,:);
    U4 = (g - 1)*(U3 - U2.^2./(2*U1));
    [U1, U2, U3, U4] = peremek(U1, U2, U3, U4, s);
end
x = ((1:N) - 1)*s.dx;  rho = U1;  v = U2./U1;  p = U4;
end

function [U1, U2, U3, U4] = peremek(U1, U2, U3, U4, s)
g = s.gamma;
U1(1) = s.rho0;  U2(1) = s.rho0*s.vbe;  U4(1) = U4(2);          % belépés
U3(1) = U4(1)/(g - 1) + U2(1)^2/(2*U1(1));
U1(end) = U1(end-1);  U2(end) = U2(end-1);  U4(end) = s.p0;     % kilépés
U3(end) = U4(end)/(g - 1) + U2(end)^2/(2*U1(end));
end
