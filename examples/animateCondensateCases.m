function animateCondensateCases(R, gifFile, nFrames)
%Save a GIF of the condensate saturation around the well over time
%   The view zooms to the condensate bank. Top: map for every case. Bottom: saturation from the well outwards.
%   R comes from runCondensateCases. Frames are closer together at early times,
%   when the condensate bank builds up. The time is written above each map.
    if nargin < 3, nFrames = 40; end
    R = R(:);
    [xr, id] = centreLine(R{1});  x = R{1}.x;  N = numel(x) - 1;  n = numel(R);  look = caseStyle(R);
    w = condensateWindow(R);
    top = max(cellfun(@(r) max(r.So(:)), R));  top = ceil(top*20)/20;
    map = interp1([0 .5 1], [1 1 1; .35 .6 .85; .03 .15 .4], linspace(0, 1, 128));  % white to dark blue
    f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 max(280*n, 720) 640]);
    t = tiledlayout(f, 5, n, 'TileSpacing', 'compact', 'Padding', 'loose');
    [h, l, ax] = deal(gobjects(n, 1));
    for i = 1:n
        ax(i) = nexttile(t, i, [3 1]);
        h(i) = pcolor(ax(i), x, x, zeros(N + 1));  set(h(i), 'EdgeColor', 'none');
        colormap(ax(i), map); clim(ax(i), [0 top]); axis(ax(i), 'equal', [-w w -w w]); box(ax(i), 'on'); set(ax(i), 'Layer', 'top');
        xlabel(ax(i), 'x (m)');  if i == 1, ylabel(ax(i), 'y (m)'); end
    end
    cb = colorbar(ax(n)); cb.Layout.Tile = 'east'; cb.Label.String = 'Condensate saturation';
    a = nexttile(t, 3*n + 1, [2 n]); hold(a, 'on');
    for i = 1:n, l(i) = plot(a, xr, nan(size(xr)), look{i}{:}); end
    xlim(a, [0 w]); ylim(a, [0 top]); grid(a, 'on'); box(a, 'on');
    xlabel(a, 'Distance from the well (m)'); ylabel(a, 'Condensate saturation');
    legend(a, cellfun(@(r) r.label, R, 'UniformOutput', false), 'Location', 'northeast');
    frac = linspace(0, 1, nFrames).^1.6;
    for k = 1:nFrames
        for i = 1:n
            m = max(1, round(frac(k)*size(R{i}.So, 2)));  s = double(R{i}.So(:, m));
            C = zeros(N + 1);  C(1:N, 1:N) = reshape(s, N, N)';  h(i).CData = C;  l(i).YData = s(id);
            title(ax(i), {R{i}.label, sprintf('%.1f days', R{i}.time(m))});
        end
        [A, cm] = rgb2ind(print(f, '-RGBImage', '-r72'), 128, 'nodither');
        wait = 0.15 + 1.85*(k == nFrames);                       % hold the last frame
        if k == 1, imwrite(A, cm, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', wait);
        else,      imwrite(A, cm, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', wait); end
    end
    close(f);
end
