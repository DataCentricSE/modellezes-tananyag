function M = readmatrix(f, varargin)
% READMATRIX  Egyszerű pótlás Octave-hoz (a CI-ellenőrzéshez): fejléces, vesszővel tagolt CSV.
M = dlmread(f, ',', 1, 0);
end
