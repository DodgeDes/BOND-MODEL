function [state0, model, schedule, nls] = setupSPE224724(varargin)
%Set up the flat 2D gas condensate case of SPE-224724
%
% SYNOPSIS:
%   [state0, model, schedule, nls] = setupSPE224724('rule', 'bond', 'tau', 4)
%
%   1000 x 1000 m, 59 x 59 cells, 100 mD, porosity 0.2, 29 MPa at the boundary,
%   one well at 22 MPa. Options are passed on to GasCondensateModel, except
%   'steps'     number of report steps (default 200, 49.75 days)
%   'stepDays'  length of a report step in days (default 0.25)
%   'pBoundary' initial and boundary pressure [Pa] (default 29 MPa)
%   'pWell'     well pressure [Pa] (default 22 MPa)
%   'grid'      'smooth' (default): every cell is 1.2 times wider than the last.
%               'paper': 43 x 43 cells of SPE-224724, coarse from 5.5 m to 50 m from the well
%   'gridLines' your own grid lines: distances from the well [m], in x and y
%   Use 'ift', 'table' for the interfacial tension table of the original main.m.
%   Otherwise parachors are used: C9 and C22 are fitted to that table (within 5%).
    [opt, extra] = merge_options(struct('steps', 200, 'stepDays', 0.25, 'pBoundary', 29e6, 'pWell', 22e6, ...
        'grid', 'smooth', 'gridLines', []), varargin{:});
    ix = find(strcmp(extra(1:2:end), 'ift'))*2;
    if ~isempty(ix) && strcmp(extra{ix}, 'table'), extra{ix} = iftTable(); end
    if ~any(strcmp(extra(1:2:end), 'parachor'))
        extra = [extra, {'parachor', [78.0 77.0 125.9 231.1 305.1 847.0]}];
    end
    gravity reset on
    x = opt.gridLines(:)';
    if isempty(x)
        switch opt.grid
            case 'smooth', x = [0.5 + cumsum([0, 0.5*1.2.^(0:27)]), 500];
            case 'paper',  x = [0.5 1 1.5 2 2.5 3 3.5 4 4.5 5 5.5 10 15 20 25 30 35 40 50 80 100 500];
            otherwise,     error('Unknown grid: %s', opt.grid);
        end
    end
    x = sort([-x, x]);
    G = computeGeometry(tensorGrid(x, x));
    rock = makeRock(G, 100*milli*darcy, 0.2);
    % Fluid: Table 1 of the paper
    names = {'CO2', 'C1', 'C2-C3', 'C4-C6', 'C9', 'C22'};
    mix = CompositionalMixture(names, [304.2 190.6 330.5 453.8 606 869.7], ...
        [7376460 4600155 4630552.5 3536242.5 2634450 1509742.5], ...
        [0.000094 0.000099 0.00016964 0.0002986 0.0004904 0.0010589], ...
        [0.225 0.008 0.119 0.226 0.359 0.788], [0.04401 0.016043 0.036 0.072 0.128 0.31]);
    mix = setBinaryInteraction(mix, zeros(6));
    z = [0.1618 0.7098 0.079 0.026 0.02 0.0034];
    [~, ~, ~, ~, ~, rhoO, rhoG] = standaloneFlash(1e5, 293.15, z, EquationOfStateModel(G, mix, 'prcorr'));
    fluid = initSimpleADIFluid('phases', 'OG', 'mu', [0.0758 0.0758]*centi*poise, 'rho', [rhoO, rhoG]);
    model = GasCondensateModel(G, rock, fluid, mix, extra{:});
    model = model.validateModel();
    sep = SeparatorGroup(EOSSeparator('pressure', 1e5, 'T', 295.15));
    sep.mode = 'moles';
    model.FacilityModel.SeparatorGroup = sep;
    % Wells and boundary
    bc = [];
    for side = {'xmin', 'ymin', 'xmax', 'ymax'}
        bc = pside(bc, G, side{1}, opt.pBoundary, 'sat', [0 1]);
    end
    bc.components = repmat(z, numel(bc.face), 1);
    W = addWell([], G, rock, round(G.cells.num/2), 'Type', 'bhp', 'comp_i', [0.5 0.5], ...
                'Name', 'Pro', 'Val', opt.pWell, 'sign', -1);
    W.components = z;
    T = 303.15;
    state0 = initCompositionalState(G, opt.pBoundary, T, [1 1], z, model.EOSModel);
    state0.T = repmat(T, G.cells.num, 1);
    h = opt.stepDays*day;  dt = rampupTimesteps((opt.steps + 1)*h, h, 1);
    schedule = simpleSchedule(dt(1:opt.steps), 'W', W, 'bc', bc);
    % Small first steps: the well opens with a sudden 7 MPa pressure drop
    sel = IterationCountTimeStepSelector('targetIterationCount', 8, 'firstRampupStep', 30*second);
    solver = BackslashSolverAD();  solver.applyLeftDiagonalScaling = true;   % well-conditioned matrix
    nls = NonLinearSolver('LinearSolver', solver, 'timeStepSelector', sel, ...
                          'maxTimestepCuts', 12, 'maxIterations', 12);
end

function t = iftTable()
    t.p = (32:-1:14)*mega*Pascal;
    t.sigma = [0 0 0 0 4.53e-5 6.03e-5 7.86e-5 1.01e-4 1.27e-4 1.58e-4 1.96e-4 2.41e-4 2.95e-4 ...
               3.62e-4 4.49e-4 5.66e-4 7.29e-4 9.52e-4 1.25e-3];
end
