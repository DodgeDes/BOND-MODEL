%% Start here: gas condensate well with Bond and capillary number effects
% Shows every step of using GasCondensateModel. Takes about 8 minutes.
% Run startup_condensate first.
mrstModule add compositional ad-core ad-props linearsolvers gas-condensate

%% 1. Choose the rule and run two cases
% 'none', 'bond', 'capillary', 'larger', 'sum' or 'pope'
rules = {'none', 'larger'};
steps = 60;                                        % 15 days; use 200 for 50 days
r = cell(size(rules));  c = cell(size(rules));
for i = 1:numel(rules)
    [state0, model, schedule, nls] = setupSPE224724('rule', rules{i}, 'tau', 4, ...
        'NbRef', 3e-6, 'NcRef', 6e-5, 'steps', steps);
    [ws, states] = simulateScheduleAD(state0, model, schedule, 'nonlinearsolver', nls);
    r{i} = condensateReport(ws, states, schedule, model, 29*mega*Pascal);
    c{i} = states{end};
    So = cellfun(@(s) s.s(:, 1).*model.getTwoPhaseFlag(s), states(:)', 'UniformOutput', false);
    r{i}.So = [So{:}];  r{i}.rule = rules{i};  r{i}.label = rules{i};    % for the GIF
    r{i}.x = unique(model.G.nodes.coords(:, 1))';
end

%% 2. Print the results
for i = 1:numel(rules)
    fprintf('%-10s oil %.0f m3, gas %.2f million m3, condensate in reservoir %.0f m3\n', ...
        rules{i}, r{i}.cumOil, r{i}.cumGas/1e6, r{i}.condensateVolume);
end

%% 3. Plot condensate saturation and productivity
G = model.G;  row = find(abs(G.cells.centroids(:, 2)) < 1e-6 & G.cells.centroids(:, 1) >= 0);
x = G.cells.centroids(row, 1);
figure('Color', 'w');
subplot(1, 2, 1); hold on
for i = 1:numel(rules), plot(x, c{i}.s(row, 1), 'LineWidth', 1.8); end
xlim([0 60]); xlabel('Distance from the well (m)'); ylabel('Condensate saturation'); legend(rules); grid on
subplot(1, 2, 2); hold on
for i = 1:numel(rules), plot(r{i}.time, r{i}.PI/r{1}.PI(1), 'LineWidth', 1.8); end
xlabel('Time (days)'); ylabel('Normalised productivity index'); legend(rules); grid on

%% 4. The numbers in every cell are stored with the results
n = c{end}.condensate;                             % IFT, BondNumber, CapillaryNumber, ...
fprintf('Largest Bond number %.2g, largest capillary number %.2g\n', max(n.BondNumber), max(n.CapillaryNumber));

%% 5. Save a GIF of the condensate saturation over time
animateCondensateCases(r, 'exampleGasCondensate.gif');
