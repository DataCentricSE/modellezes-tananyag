function [t, C] = explicit_euler(f, tveg, c0, dt, varargin)
% EXPLICIT_EULER  c_{i+1} = c_i + dt*f(t_i, c_i)  rögzített lépésközzel.
n = round(tveg/dt);
t = (0:n)'*dt;
C = zeros(n+1, numel(c0));
C(1,:) = c0(:)';
for i = 1:n
    C(i+1,:) = C(i,:) + dt*f(t(i), C(i,:)', varargin{:})';
end
end
