function r = rmse_(y, yh)
% RMSE_  Négyzetes középhiba gyöke (root mean squared error).
r = sqrt(mean((y - yh).^2));
end
