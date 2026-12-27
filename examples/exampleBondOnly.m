%% Only the Bond number
% The Bond number (gravity) is the only effect. This is the case of SPE-224724.
% Bond acts where IFT is lowest, at the outer part of the condensate bank.
% The full run takes about 12 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond only', {'rule', 'bond'}};
R = runCondensateCases('highViscous', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleBondOnly.gif');         % condensate saturation over time
