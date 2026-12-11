function y = kombinalt_E(t, p, A)
% KOMBINALT_E  Megkerülő ág + (dugóáram -> TKE) főág impulzusválasza.
%   p = [beta tp tm]: a megkerülő áram hányada, a dugóáramú szakasz és a TKE
%   tartózkodási ideje [h]; A: a görbe alatti terület (q/B).
%   A megkerülő ág impulzusa t = 0-ban jelenik meg (Dirac-delta), ezért a mért
%   pontokban csak a főág járuléka látszik: (1 - beta)*A*exp(-(t - tp)/tm)/tm.
beta = p(1);  tp = p(2);  tm = p(3);
y = (1 - beta)*A/tm*exp(-(t - tp)/tm).*(t >= tp);
end
