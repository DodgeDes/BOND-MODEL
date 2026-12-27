%% Which force controls the condensate? Four scenarios on the same reservoir
% Only the pressures change.
%   Drawdown decides between the viscous force and the Bond number.
%   IFT decides whether either of them can beat the capillary force.
% The full run takes about 15 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
names = {'highViscous', 'bondHigh', 'lowViscous', 'capillaryForce'};
R = cell(4, 1);
for i = 1:4
    q = runCondensateCases(names{i}, {'Larger ratio (both)', {'rule', 'larger'}}, steps);  R{i} = q{1};
end

%% Count the cells controlled by each force and plot the numbers
color = [.1 .6 .2; .85 .4 0; .5 .2 .7; 0 0 0];
[x, id] = centreLine(R{1});
figure('Color', 'w', 'Position', [0 0 1500 420]);
for i = 1:4
    c = R{i}.state.condensate;  two = c.BondNumber > 0;  on = two(id)';
    rb = c.BondNumber/R{i}.NbRef;  rc = c.CapillaryNumber/R{i}.NcRef;
    fprintf('%s: viscous %d cells, Bond %d cells, capillary force %d cells\n', R{i}.title, ...
        nnz(two & rc > 1 & rc >= rb), nnz(two & rb > 1 & rb > rc), nnz(two & max(rb, rc) <= 1));
    part = strsplit(R{i}.title, ' (');  R{i}.label = part{1};  R{i}.color = color(i, :);
    subplot(1, 4, i);
    h = semilogy(x(on), rb(id(on)), 'o-', x(on), rc(id(on)), 'o-', [0 50], [1 1], 'k--', 'LineWidth', 1.5);
    h(1).Color = [.85 .4 0];  h(2).Color = [.1 .6 .2];
    xlim([0 50]); ylim([0.003 20]); grid on; title({part{1}, ['(' part{2}]});
    xlabel('Distance from the well (m)'); ylabel('Number / its reference');
    legend('Bond', 'Capillary (viscous)', 'Effect starts', 'Location', 'southoutside');
end
animateCondensateCases(R, 'exampleForceRegimes.gif');
