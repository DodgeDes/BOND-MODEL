function look = caseStyle(R)
%Line style per case: one colour per rule, lighter to darker when a rule is repeated
%   A field 'color' in a case replaces this.
    rules = {'none', 'bond', 'capillary', 'larger', 'sum', 'pope'};
    color = [0 0 0; .85 .4 0; .1 .6 .2; 0 .2 .9; .5 .2 .7; .1 .55 .75];
    style = {'-', '--', '-.', '-', '--', '-.'};
    k = cellfun(@(r) find(strcmp(rules, r.rule)), R);  look = cell(numel(R), 1);
    for i = 1:numel(R)
        if isfield(R{i}, 'color'), look{i} = {'-', 'Color', R{i}.color, 'LineWidth', 1.8}; continue, end
        n = nnz(k == k(i));  j = nnz(k(1:i) == k(i));  s = style{k(i)};  w = 1;
        if n > 1, repeated = {':', '--', '-'};  s = repeated{mod(j - 1, 3) + 1};  w = 0.6 + 0.4*j/n; end
        look{i} = {s, 'Color', 1 - (1 - color(k(i), :))*w, 'LineWidth', 1.8};
    end
end
