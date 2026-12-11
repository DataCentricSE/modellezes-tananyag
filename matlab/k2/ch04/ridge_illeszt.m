function [w, w0] = ridge_illeszt(Z, y, lambda)
% RIDGE_ILLESZT  Ridge-regresszió standardizált bemenetekkel: a tengelymetszet (w0 = átlag)
%   nem büntetett, w = (Z'Z + lambda I)^(-1) Z'(y - átlag).
w0 = mean(y);
w = (Z.'*Z + lambda*eye(size(Z, 2)))\(Z.'*(y - w0));
end
