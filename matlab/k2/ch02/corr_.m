function r = corr_(x, y)
% CORR_  Pearson-féle korrelációs együttható két vektor között.
c = corrcoef(x, y);  r = c(1, 2);
end
