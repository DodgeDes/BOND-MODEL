classdef InterfacialTension < StateFunction
%Gas-condensate interfacial tension [N/m]
%   Parachor method: sigma^(1/4) = sum_i P_i*(cL*x_i - cV*y_i), with sigma in
%   mN/m and molar densities in mol/cm^3, or a table of sigma against pressure.
    methods
        function gp = InterfacialTension(model, varargin)
            gp@StateFunction(model, varargin{:});
            gp = gp.dependsOn('pressure', 'state');
            if ischar(model.ift)
                assert(strcmp(model.ift, 'parachor'), 'ift must be ''parachor'' or a struct with fields p and sigma');
                gp = gp.dependsOn({'Density', 'ComponentPhaseMoleFractions'}, 'PVTPropertyFunctions');
            end
            gp.label = '\sigma';
        end

        function sigma = evaluateOnDomain(prop, model, state)
            if isstruct(model.ift)
                p = model.getProp(state, 'pressure');
                f = @(q) max(interp1(model.ift.p, model.ift.sigma, q, 'makima', 'extrap'), 0);
                pv = value(p); h = 100;                       % table slope over 200 Pa
                sigma = f(pv) + (f(pv + h) - f(pv - h))./(2*h).*(p - pv);
            else
                [rho, X] = prop.getEvaluatedExternals(model, state, 'Density', 'ComponentPhaseMoleFractions');
                L = model.getLiquidIndex(); V = model.getVaporIndex();
                sigma = parachorIFT(rho{L}, rho{V}, X(:, L), X(:, V), ...
                                    model.EOSModel.CompositionalMixture.molarMass, model.parachor);
            end
        end
    end
end
