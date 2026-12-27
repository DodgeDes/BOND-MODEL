classdef BondNumber < StateFunction
%Bond number N_B = drho*g*K/sigma (SPE-224724 Eq 4, K in place of L^2)
%   Zero in cells with a single phase.
    methods
        function gp = BondNumber(model, varargin)
            gp@StateFunction(model, varargin{:});
            gp = gp.dependsOn('InterfacialTension');
            gp = gp.dependsOn('Density', 'PVTPropertyFunctions');
            gp.label = 'N_B';
        end

        function Nb = evaluateOnDomain(prop, model, state)
            sigma = prop.getEvaluatedDependencies(state, 'InterfacialTension');
            rho = prop.getEvaluatedExternals(model, state, 'Density');
            drho = abs(rho{model.getLiquidIndex()} - rho{model.getVaporIndex()});
            K = model.rock.perm(:, end);                      % along gravity in 3D
            Nb = model.getTwoPhaseFlag(state).*drho.*(model.gravityConstant.*K)./iftFloor(sigma);
        end
    end
end
