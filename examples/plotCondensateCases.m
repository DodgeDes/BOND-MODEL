function f = plotCondensateCases(R)
%Plot condensate saturation, productivity and the Bond and capillary numbers
%   R comes from runCondensateCases. The numbers are those of the last case.
    [xr, id] = centreLine(R{1});
    color = [.85 .4 0; .1 .6 .2];  look = caseStyle(R);
    f = figure('Color', 'w', 'Position', [50 50 1400 480]);
    t = tiledlayout(1, 3, 'TileSpacing', 'compact');  title(t, R{1}.title, 'FontWeight', 'bold');
    label = cellfun(@(r) r.label, R, 'UniformOutput', false);
    nexttile; hold on
    for i = 1:numel(R), plot(xr, R{i}.state.s(id, 1), look{i}{:}); end
    xlim([0 condensateWindow(R)]); xlabel('Distance from the well (m)'); ylabel('Condensate saturation');
    title(sprintf('Condensate after %.0f days', R{1}.time(end)));
    legend(label, 'Location', 'southoutside', 'NumColumns', 2); grid on; box on
    nexttile; hold on
    for i = 1:numel(R), plot(R{i}.time, R{i}.PI/R{1}.PI(1), look{i}{:}); end
    xlabel('Time (days)'); ylabel('Normalised productivity index'); title('Well productivity'); grid on; box on
    nexttile; hold on
    r = R{end};  c = r.state.condensate;  on = c.BondNumber(id) > 0;
    plot(xr(on), c.BondNumber(id(on))/r.NbRef, '-o', 'Color', color(1, :), 'LineWidth', 1.8);
    plot(xr(on), c.CapillaryNumber(id(on))/r.NcRef, '-o', 'Color', color(2, :), 'LineWidth', 1.8);
    plot([0 50], [1 1], 'k--');  set(gca, 'YScale', 'log');  xlim([0 50]); ylim([0.003 20]);
    xlabel('Distance from the well (m)'); ylabel('Number / its reference'); title(['Numbers in the case: ' r.label]);
    legend({'Bond', 'Capillary (viscous)', 'Effect starts'}, 'Location', 'southoutside', 'NumColumns', 3); grid on; box on
end
