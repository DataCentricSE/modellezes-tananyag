function H = halton(n, bazisok)
% HALTON  Az első n Halton-pont (kvázi-véletlen sorozat) a megadott prímbázisokkal.
%   H = halton(1000, [2 3]) – 1000 x 2-es mátrix a [0,1)^2 egységnégyzetben.
%   Az i-edik pont j-edik koordinátája az i szám bazisok(j) alapú számjegyeinek
%   tükrözése a tizedesvesszőre (van der Corput-sorozat).
H = zeros(n, numel(bazisok));
for j = 1:numel(bazisok)
    b = bazisok(j);
    for i = 1:n
        f = 1;  r = 0;  k = i;
        while k > 0
            f = f/b;  r = r + f*mod(k, b);  k = floor(k/b);
        end
        H(i, j) = r;
    end
end
end
