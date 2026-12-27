%% Check of the base case (no Bond or capillary effect) against steady-state theory
% After some time the flow around the well is steady. The flowing mixture then equals the
% feed everywhere, so the condensate saturation follows from the flash at each pressure:
%   (kro*rho_o/(mu_o*M_o)) / (krg*rho_g/(mu_g*M_g)) = L/(1 - L)
% The pressure follows from radial flow with a pseudopressure. Neither uses a grid.
% Takes about 10 minutes. Run startup_condensate first.
steps = [];                                        % [] is the full run (50 days)
cases = {'Smooth grid', {'rule', 'none'}; 'Grid of SPE-224724', {'rule', 'none', 'grid', 'paper'}};
if ~exist('R', 'var'), R = runCondensateCases('highViscous', cases, steps); end

%% Steady-state theory
common = condensateScenario('highViscous');
[state0, model, schedule] = setupSPE224724(common{:}, 'rule', 'none', 'steps', 1);
nc = model.G.cells.num;  p = linspace(21.9e6, 29.1e6, nc)';
s = state0;  s.pressure = p;  s = model.initStateFunctionContainers(model.computeFlash(s, inf));
[rho, mu, X] = model.getProps(s, 'Density', 'Viscosity', 'ComponentPhaseMoleFractions');
M = model.EOSModel.CompositionalMixture.molarMass;  [Mo, Mg] = deal(0);
for i = 1:numel(M), Mo = Mo + X{i, 1}*M(i);  Mg = Mg + X{i, 2}*M(i); end
two = model.getTwoPhaseFlag(s);  lo = rho{1}./mu{1};  lg = rho{2}./mu{2};
so = zeros(nc, 1);  lam = lg;
for i = find(two)'
    f = @(q) max((q - 0.2)/0.8, 0)^2*lo(i)/Mo(i)*(1 - s.L(i)) - (1 - q)^2*lg(i)/Mg(i)*s.L(i);
    so(i) = fzero(f, [0.2 1]);  lam(i) = ((so(i) - 0.2)/0.8)^2*lo(i) + (1 - so(i))^2*lg(i);
end
W = schedule.control(1).W;  rw = W.r(1);  re = 1.0787*500;       % square with the same flow as a circle
m = cumtrapz(p, lam);  mw = interp1(p, m, 22e6);  me = interp1(p, m, 29e6);
r = rw*(re/rw).^((m - mw)/(me - mw));  edge = max(r(two));

%% Compare
figure('Color', 'w', 'Position', [0 0 900 420]); hold on
plot([r(two); edge; 60], [so(two); 0; 0], 'k-', 'LineWidth', 1.8);
marker = {'o', 's'};  color = [0 .2 .9; .85 .4 0];
for i = 1:2
    [d, id] = centreLine(R{i});  S = double(R{i}.So(id, end));
    th = interp1(p, so.*two, R{i}.state.pressure(id));  on = S > 0;
    fprintf('%-20s largest difference in So at the same pressure %.4f, bank edge between %.1f and %.1f m\n', ...
        R{i}.label, max(abs(S(on) - th(on))), d(find(on, 1, 'last')), d(find(on, 1, 'last') + 1));
    plot(d, S, marker{i}, 'Color', color(i, :), 'MarkerFaceColor', color(i, :), 'MarkerSize', 5);
end
fprintf('Exact bank edge %.1f m\n', edge);
xlim([0 40]); ylim([0 0.45]); grid on; box on
xlabel('Distance from the well (m)'); ylabel('Condensate saturation');
title('Base case against steady-state theory'); legend([{'Theory (no grid)'}, cases(:, 1)'], 'Location', 'northeast');
