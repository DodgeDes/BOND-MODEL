% Run with MRST started. Stops with an error if any check fails.
s = (0:0.01:1)'; 
for m = {'fixed','moving'}, for tau = [0.25 0.5 1 2 4]
    f = @(R) condensateRelPerm(s, 1-s, R, 'tau', tau, 'method', m{1});
    [o0,g0] = f(0.5); [o1,g1] = f(1); [o2,g2] = f(1+1e-6);
    assert(max(abs(o0 - max((s-.2)/.8,0).^2)) < 1e-14 && max(abs(g0-(1-s).^2)) < 1e-14); % base curve
    assert(max(abs([o1-o0; g1-g0])) < 1e-12);                                             % off below 1
    assert(max(abs([o2-o1; g2-g1])) < 1e-5);                                              % no jump
    [oi,gi] = f(1e9); assert(max(abs([oi-s; gi-(1-s)])) < 1e-6);                          % miscible limit
    po = o0; pg = g0;
    for R = 1:0.05:20                                                                    % grows with R
        [o,g] = f(R); assert(all(o >= po-1e-12) && all(g >= pg-1e-12)); po = o; pg = g;
        assert(all(o>=0 & o<=1 & g>=0 & g<=1) && all(diff(o) >= -1e-12));
    end
end, end
% same numbers as the validated 50-day tau = 4 run (eqKr in baseline/eq_tau4.m)
N = .5; X = 1-exp(-N/4); e = .2*X; c = @(x) max(min(x,1),0);
[o,g] = condensateRelPerm(s, 1-s, 2, 'tau', 4);
assert(max(abs(o-(N*c((s-.2)/.8).^2+(1-N)*c((s-e)/(1-e))))) < 1e-14 && max(abs(g-(N*(1-s).^2+(1-N)*(1-s)))) < 1e-14);
% derivatives against finite differences
x = [.05 .15 .3 .6 .9]'; a = initVariablesADI(x); h = 1e-7;
for m = {'fixed','moving'}
    [o,g] = condensateRelPerm(a, 1-a, 3, 'tau', 4, 'method', m{1});
    [op,gp] = condensateRelPerm(x+h, 1-x-h, 3, 'tau', 4, 'method', m{1});
    [om,gm] = condensateRelPerm(x-h, 1-x+h, 3, 'tau', 4, 'method', m{1});
    assert(max(abs(diag(full(o.jac{1})) - (op-om)/(2*h))) < 1e-6 && max(abs(diag(full(g.jac{1})) - (gp-gm)/(2*h))) < 1e-6);
end
fprintf('ALL CHECKS PASSED\n');
