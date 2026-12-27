function op = cellSpeedOperator(G, operators)
%Turn face values (flux, or T*dPhi) into the size of the vector in each cell
%   In each direction the absolute face values are averaged, so a cell with a
%   well, where flow comes in from both sides, does not cancel to zero.
%   Interior faces only. Exact for uniform flow away from the boundary on
%   Cartesian grids.
    nc = G.cells.num;  f = find(operators.internalConn);  nf = numel(f);
    N = operators.N;   A = G.faces.areas(f);
    n = G.faces.normals(f, :)./A;
    W = cell(1, G.griddim);
    for d = 1:G.griddim
        w = zeros(nf, 2);
        for side = 1:2
            c = N(:, side);
            dist = abs(sum((G.faces.centroids(f, :) - G.cells.centroids(c, :)).*n, 2));
            w(:, side) = dist./G.cells.volumes(c).*abs(n(:, d)); % area cancels: value is a total over the face
        end
        W{d} = sparse(N(:), [1:nf, 1:nf]', w(:), nc, nf);
    end
    op = struct('W', {W}, 'magnitude', @(q) magnitude(W, q));
end

function v = magnitude(W, q)
    v2 = 0;  a = abs(q);
    for d = 1:numel(W), v2 = v2 + (W{d}*a).^2; end
    v = (v2 + 1e-40).^0.5;                                    % finite derivative at zero flow
end
