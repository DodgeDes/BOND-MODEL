%% High viscous force
% Large drawdown, so the gas flows fast.
% The capillary number controls near the well and the Bond number further out.
% The full run takes about 25 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond only', {'rule', 'bond'}
         'Capillary only', {'rule', 'capillary'}
         'Larger ratio (both)', {'rule', 'larger'}};
R = runCondensateCases('highViscous', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleHighViscous.gif');         % condensate saturation over time
