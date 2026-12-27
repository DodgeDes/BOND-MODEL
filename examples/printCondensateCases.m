function printCondensateCases(R)
%Print the results of runCondensateCases, compared with the first case
    b = R{1};
    fprintf('\n%s, %.0f days\n%-24s %10s %12s %14s %12s\n', b.title, b.time(end), 'Case', 'Oil (m3)', ...
        'Gas (1e6 m3)', 'Condensate(m3)', 'PI change');
    for i = 1:numel(R)
        r = R{i};
        fprintf('%-24s %10.0f %12.3f %14.0f %+11.1f%%\n', r.label, r.cumOil, r.cumGas/1e6, ...
            r.condensateVolume, 100*(r.PI(end)/b.PI(end) - 1));
    end
end
