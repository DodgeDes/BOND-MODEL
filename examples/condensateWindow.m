function w = condensateWindow(R)
%Distance from the well [m] that holds all cells with more than 2% condensate (15, 30 or 60 m)
    far = 0;
    for i = 1:numel(R)
        [d, id] = centreLine(R{i});  far = max([far, d(any(R{i}.So(id, :) > 0.02, 2))]);
    end
    w = [15 30 60];  w = w(find(w >= min(far, 60), 1));
end
