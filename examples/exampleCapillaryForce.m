%% Capillary force dominates
% Small drawdown far below the dew point: IFT is high and the flow is slow.
% Neither number reaches its reference, so all cases give the same result.
% The full run takes about 15 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond only', {'rule', 'bond'}
         'Capillary only', {'rule', 'capillary'}
         'Larger ratio (both)', {'rule', 'larger'}};
R = runCondensateCases('capillaryForce', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleCapillaryForce.gif');         % condensate saturation over time
