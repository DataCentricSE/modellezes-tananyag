function Rn = recirkulacio(R, p)
% RECIRKULACIO  A reaktor–szeparátor kör szakított (tear) áramának új értéke.
%   R – a recirkuláltatott A-áram becsült értéke (kmol/h)
%   p.F0 – friss betáplálás, p.X – egyszeri átmenetre vett konverzió,
%   p.r  – a szeparátorban visszanyert el nem reagált A hányada
Rn = p.r*(1 - p.X)*(p.F0 + R);
end
