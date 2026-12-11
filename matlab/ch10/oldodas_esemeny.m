function [ertek, megall, irany] = oldodas_esemeny(~, r)
% OLDODAS_ESEMENY  Eseményfüggvény az ode45-höz: a szemcse sugara (gyakorlatilag) nullára csökkent.
ertek = r - 1e-9;  megall = 1;  irany = -1;
end
