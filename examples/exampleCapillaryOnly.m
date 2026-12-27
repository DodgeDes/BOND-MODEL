%% Only the capillary number
% The capillary number (viscous force) is the only effect, on the same case as exampleBondOnly.
% It acts near the well, where the gas is fast.
% The full run takes about 14 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Capillary only', {'rule', 'capillary'}};
R = runCondensateCases('highViscous', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleCapillaryOnly.gif');         % condensate saturation over time
