classdef TrappingNumber < StateFunction
%Trapping number of Pope et al. (2000), N_T = |K*(grad(Phi_g) + g*(rho_g-rho_o)*grad(D))|/sigma
%   With Phi = p - rho*g*D the bracket equals grad(Phi_o), the potential
%   gradient of the trapped condensate. Viscous and gravity forces are
%   therefore added as vectors. In a flat model the gravity part is zero.
    methods
        function gp = TrappingNumber(model, varargin)
            gp@StateFunction(model, varargin{:});
            gp = gp.dependsOn('InterfacialTension');
            gp = gp.dependsOn('PhasePotentialDifference', 'FlowDiscretization');
            gp.label = 'N_T';
        end

        function Nt = evaluateOnDomain(prop, model, state)
            sigma = prop.getEvaluatedDependencies(state, 'InterfacialTension');
            dPhi = prop.getEvaluatedExternals(model, state, 'PhasePotentialDifference');
            f = model.cellSpeed.magnitude(model.operators.T.*dPhi{model.getLiquidIndex()});
            Nt = model.getTwoPhaseFlag(state).*f./iftFloor(sigma);
        end
    end
end
