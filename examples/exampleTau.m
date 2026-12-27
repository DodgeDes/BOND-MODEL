%% Effect of the delay parameter tau
% tau delays the separation of the phases: a larger tau gives a lower residual saturation.
% The full run takes about 15 minutes. Set steps = 10 for a quick look.
% Run startup_condensate first.
steps = [];                                        % [] is the full run
cases = {'No effect', {'rule', 'none'}
         'Bond, tau = 0.25', {'rule', 'bond', 'tau', 0.25}
         'Bond, tau = 1', {'rule', 'bond', 'tau', 1}
         'Bond, tau = 4', {'rule', 'bond', 'tau', 4}};
R = runCondensateCases('bondHigh', cases, steps);
plotCondensateCases(R);
animateCondensateCases(R, 'exampleTau.gif');         % condensate saturation over time
