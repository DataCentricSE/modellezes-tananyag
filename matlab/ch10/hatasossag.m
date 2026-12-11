function eta = hatasossag(phi, alak)
% HATASOSSAG  Elsőrendű reakció hatásossági tényezője kvázihomogén szemcsében.
%   phi: Thiele-modulus (lap: L*sqrt(k*rho_s/D), gömb: R*sqrt(k*rho_s/D)),
%   alak: 'lap' vagy 'gomb'.
switch alak
    case 'lap',  eta = tanh(phi)./phi;
    case 'gomb', eta = 3./phi.^2.*(phi.*coth(phi) - 1);
end
end
