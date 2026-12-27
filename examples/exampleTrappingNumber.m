%% Three ways to combine Bond and capillary number
% larger: the larger ratio controls. sum: the ratios are added.
% pope: trapping number of Pope et al. (2000).
% The full run takes about 25 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Larger ratio (both)', {'rule', 'larger'}
         'Sum', {'rule', 'sum'}
         'Pope trapping number', {'rule', 'pope'}};
R = runCondensateCases('highViscous', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleTrappingNumber.gif');         % condensate saturation over time
