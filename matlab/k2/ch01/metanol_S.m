function S = metanol_S(TC, Pbar)
% METANOL_S  A metanolreaktor (I. kötet, 21. fejezet) szelektivitása adott T [°C] és P [bar] mellett.
persistent F0 W
if isempty(F0)
    F0 = 36500*[0.10 0.08 0.80 0.004 0.016];
    W = 7900*pi*0.04^2/4*12*1775*0.6;
end
S = zeros(size(TC));
for i = 1:numel(TC)
    [~, F] = metanol_futtat(F0, TC(i) + 273.15, Pbar(i)*1e5, W);
    S(i) = F(end, 5)/F(end, 1);
end
end
