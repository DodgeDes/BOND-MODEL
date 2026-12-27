function R = runCondensateCases(scenario, cases, steps)
%Run several relative permeability options on one scenario and print a summary
%
% SYNOPSIS:
%   R = runCondensateCases('highViscous', {'No effect', {'rule', 'none'}; 'Bond only', {'rule', 'bond'}})
%
%   scenario - name, see condensateScenario
%   cases    - one row per case: label, options for GasCondensateModel (tau = 4 unless given)
%   steps    - number of report steps, [] for the full run
%   R        - cell array with the fields of condensateReport, plus label, rule and
%              state (saturation, pressure and the numbers of the last step) and
%              So (condensate saturation, one column per report step) and x (grid lines)
    [common, info] = condensateScenario(scenario);
    if nargin < 3 || isempty(steps), steps = info.steps; end
    R = cell(size(cases, 1), 1);
    for i = 1:numel(R)
        [state0, model, schedule, nls] = setupSPE224724('tau', 4, common{:}, 'steps', steps, cases{i, 2}{:});
        [ws, states] = simulateScheduleAD(state0, model, schedule, 'nonlinearsolver', nls);
        r = condensateReport(ws, states, schedule, model, state0.pressure(1));
        s = states{end};
        r.state = struct('s', s.s, 'pressure', s.pressure, 'condensate', s.condensate);
        So = cellfun(@(s) s.s(:, model.getLiquidIndex()).*model.getTwoPhaseFlag(s), states(:)', 'UniformOutput', false);
        r.So = single([So{:}]);
        r.x = unique(model.G.nodes.coords(:, 1))';
        r.label = cases{i, 1};  r.rule = model.rule;  r.title = info.title;
        r.NbRef = model.NbRef;  r.NcRef = model.NcRef;
        R{i} = r;
    end
    printCondensateCases(R);
end
