function dy = robertson(~, y)
% ROBERTSON  Robertson-féle merev reakciókinetikai tesztfeladat (A -> B, 2B -> B + C, B + C -> A + C).
dy = [-0.04*y(1) + 1e4*y(2)*y(3);
       0.04*y(1) - 1e4*y(2)*y(3) - 3e7*y(2)^2;
       3e7*y(2)^2];
end
