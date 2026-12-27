function [d, id] = centreLine(r)
%Cells from the well to the right boundary: distance to the well [m] and cell numbers
%   r is one case from runCondensateCases. The well is in the middle of the grid.
    n = numel(r.x) - 1;  c = (n + 1)/2;
    id = (c - 1)*n + (c:n);  d = (r.x(c:n) + r.x(c+1:n+1))/2;
end
