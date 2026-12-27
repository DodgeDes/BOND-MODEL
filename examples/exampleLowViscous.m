%% Low viscous force
% Very small drawdown, so the gas flows slowly and the capillary number never reaches its reference.
% Only the Bond number is active.
% The full run takes about 15 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond only', {'rule', 'bond'}
         'Capillary only', {'rule', 'capillary'}
         'Larger ratio (both)', {'rule', 'larger'}};
R = runCondensateCases('lowViscous', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleLowViscous.gif');         % condensate saturation over time
