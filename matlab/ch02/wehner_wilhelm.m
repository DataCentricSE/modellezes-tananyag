function X = wehner_wilhelm(Pe, Da)
% WEHNER_WILHELM  Elsőrendű reakció konverziója axiális diszperziós
% csőreaktorban, Danckwerts-féle peremfeltételekkel (zárt alakú megoldás).
a = sqrt(1 + 4*Da./Pe);
X = 1 - 4*a.*exp(Pe/2)./((1 + a).^2.*exp(a.*Pe/2) - (1 - a).^2.*exp(-a.*Pe/2));
end
