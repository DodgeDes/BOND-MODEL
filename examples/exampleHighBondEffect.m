%% High Bond effect
% Small drawdown just below the dew point: IFT is low and the flow is slow.
% The Bond number controls almost the whole two-phase region.
% The full run takes about 15 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond only', {'rule', 'bond'}
         'Capillary only', {'rule', 'capillary'}
         'Larger ratio (both)', {'rule', 'larger'}};
R = runCondensateCases('bondHigh', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleHighBondEffect.gif');         % condensate saturation over time
