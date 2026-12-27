% Checks of the numbers inside the solver. Run with MRST and gas-condensate loaded.
gravity reset on
rel = @(a, b) max(abs(a(:) - b(:))./abs(b(:)));
%% 1 Cell magnitude is exact for uniform flow, also with uneven cells
G = computeGeometry(tensorGrid([0 1 3 4 8 9 12], [0 2 3 7 8 10], [0 1 4 5 7]));
rock = makeRock(G, 100*milli*darcy, 0.2);  op = setupOperatorsTPFA(G, rock);
g = [3 -2 5]*1e4;  p = G.cells.centroids*g';                       % linear pressure
K = 100*milli*darcy;  c = cellSpeedOperator(G, op);
m = c.magnitude(op.T.*op.Grad(p));
in = accumarray(op.N(:), 1, [G.cells.num 1]) == 6;                  % away from the boundary
assert(any(in) && rel(m(in), K*norm(g)) < 1e-10);
fprintf('1 cell magnitude ok\n');
%% 2 Numbers in the model against hand formulas
[state0, model] = setupSPE224724('rule', 'larger', 'tau', 4, 'steps', 1);
G = model.G;  nc = G.cells.num;  z = state0.components(1, :);
xy = G.cells.centroids;  s = state0;
s.pressure = 25e6 + 2e3*xy(:,1);                                   % 24.4 to 25.6 MPa, two-phase
s = model.computeFlash(s, inf);  s = model.initStateFunctionContainers(s);
[sig, Nb, Nt, rho, mu] = model.getProps(s, 'InterfacialTension', 'BondNumber', 'TrappingNumber', 'Density', 'Viscosity');
assert(all(model.getTwoPhaseFlag(s)));
K = model.rock.perm(1);
assert(rel(Nb, (rho{1}-rho{2})*9.80665*K./sig) < 1e-12);
in = abs(xy(:,1)) < 4 & abs(xy(:,2)) < 4;
assert(rel(Nt(in), K*2e3./sig(in)) < 1e-6);                        % |K grad p|/sigma in a flat model
lam = 1e4*ones(size(model.operators.T));  s.condensate.gasFaceMobility = lam;
s2 = model.initStateFunctionContainers(model.reduceState(s, true));
Nc = model.getProp(s2, 'CapillaryNumber');
assert(rel(Nc(in), mu{2}(in).*1e4*K*2e3./sig(in)) < 1e-6);         % mu_g*v_g/sigma
tab = setupTable();  s3 = s0_(state0, model, tab.p);              % parachor IFT against the paper's table
sg3 = model.getProp(s3, 'InterfacialTension');
assert(rel(sg3(1:14), tab.sigma) < 0.06);
fprintf('2 IFT, Bond, trapping and capillary numbers ok\n');
%% 3 Vertical column at rest: N_T equals drho*g*K/sigma when the gas is static
Gv = computeGeometry(cartGrid([1 1 20], [10 10 20]));  rv = makeRock(Gv, K, .2);  ov = setupOperatorsTPFA(Gv, rv);
cv = cellSpeedOperator(Gv, ov);  D = Gv.cells.centroids(:,3);  rg = 390; ro = 630; sg_ = 6e-5;
dPhiO = ov.Grad(25e6 + rg*9.80665*D) - ro*9.80665*ov.Grad(D);      % gas hydrostatic
nt = cv.magnitude(ov.T.*dPhiO)/sg_;  nb = (ro-rg)*9.80665*K/sg_;
assert(rel(nt(2:end-1), nb) < 1e-8);
fprintf('3 trapping number equals Bond number for static gas ok\n');
%% 4 Derivatives of kr through all numbers (implicit coupling), against finite differences
s = state0;  s.pressure = 26.3e6 + 1.5e5*sin(xy(:,1)/7).*cos(xy(:,2)/5);  s = model.computeFlash(s, inf);
s.wellSol = [];
for rule = {'bond','capillary','larger','sum','pope'}
    [~, md] = setupSPE224724('rule', rule{1}, 'tau', 4, 'NcRef', 3e-6, 'steps', 1);
    f = @(st) md.getProp(md.initStateFunctionContainers(st), 'RelativePermeability');
    sad = s;  sad.pressure = initVariablesADI(s.pressure);
    [sad.x, sad.y, sad.L] = deal(s.x, s.y, s.L);
    ka = f(sad);  d = zeros(nc,1); rng(1); d(:) = randn(nc,1);  h = 1;  % Pa
    sp = s; sp.pressure = s.pressure + h*d;  sm = s; sm.pressure = s.pressure - h*d;
    for ph = 1:2
        kp = f(sp); km = f(sm);  fd = (kp{ph} - km{ph})/(2*h);
        if isa(ka{ph}, 'ADI'), an = ka{ph}.jac{1}*d; else, an = 0*d; end
        e = abs(an - fd);  assert(prctile_(e, 99) < 1e-3*max(abs(fd)) + 1e-14, 'derivative error in rule %s', rule{1});
    end
    assert(any(fd ~= 0), 'no sensitivity in rule %s', rule{1});
end
fprintf('4 derivatives ok\n');
%% 5 Wrong input is refused
bad = {{'rule','bnd'}, {'tau',0}, {'coupling','x'}};
for i = 1:numel(bad)
    ok = false;  try, setupSPE224724(bad{i}{:}); catch, ok = true; end %#ok
    assert(ok, 'bad option accepted');
end
fprintf('5 input checks ok\nMODULE CHECKS PASSED\n');
function t = setupTable()
    t.p = (27:-1:14)*1e6;  t.sigma = [6.03 7.86 10.1 12.7 15.8 19.6 24.1 29.5 36.2 44.9 56.6 72.9 95.2 125]*1e-5;
end
function s = s0_(s, model, p)
    s.pressure(:) = 25e6;  s.pressure(1:numel(p)) = p;
    s = model.initStateFunctionContainers(model.computeFlash(s, inf));
end
function v = prctile_(x, q), x = sort(x); v = x(max(1, round(q/100*numel(x)))); end
