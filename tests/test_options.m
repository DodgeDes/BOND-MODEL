% Checks of the options np, krbO/krbG and tau in condensateRelPerm (paper Eqs 5-7)
so = linspace(0, 1, 101)';  sg = 1 - so;  R = 2.5;  tau = 4;  N = 1/R;
kb = {max((so - 0.2)/0.8, 0).^2, sg.^2};                           % Fig 4b
Se = 0.2 - 0.2*exp(-N/tau);  km = {max((so - Se)/(1 - Se), 0), sg};  % Eqs 5 and 6
for np = [1 2 3.4]
    [o, g] = condensateRelPerm(so, sg, R, 'tau', tau, 'np', np);
    w = N^(1/np);                                                  % Eq 7
    assert(max(abs(o - (w*kb{1} + (1 - w)*km{1}))) < 1e-14 && max(abs(g - (w*kb{2} + (1 - w)*km{2}))) < 1e-14);
end
[o1, g1] = condensateRelPerm(so, sg, 1, 'np', 3.4, 'tau', tau);    % no effect at the threshold
assert(isequal(o1, kb{1}) || max(abs(o1 - kb{1})) < 1e-14);  assert(max(abs(g1 - kb{2})) < 1e-14);
[o2, g2] = condensateRelPerm(so, sg, R, 'krbO', @(s) s.^3, 'krbG', @(s) s.^1.5, 'tau', tau);
assert(max(abs(o2 - (N*so.^3 + (1 - N)*km{1}))) < 1e-14 && max(abs(g2 - (N*sg.^1.5 + (1 - N)*sg))) < 1e-14);
prev = -inf;                                                       % larger tau: more mobile condensate
for t = [0.25 1 4], v = condensateRelPerm(0.15, 0.85, R, 'tau', t); assert(v > prev); prev = v; end
fprintf('OPTION CHECKS PASSED\n');
