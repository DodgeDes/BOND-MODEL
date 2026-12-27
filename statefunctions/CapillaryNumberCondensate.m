classdef CapillaryNumberCondensate < StateFunction
%Capillary number N_C = mu_g*v_g/sigma with the Darcy gas velocity
%   v_g uses the current potential gradient and the gas mobility of the last
%   converged step, because gas mobility itself depends on N_C.
    methods
        function gp = CapillaryNumberCondensate(model, varargin)
            gp@StateFunction(model, varargin{:});
            gp = gp.dependsOn('InterfacialTension');
            gp = gp.dependsOn('Viscosity', 'PVTPropertyFunctions');
            gp = gp.dependsOn('PhasePotentialDifference', 'FlowDiscretization');
            gp = gp.dependsOn('s', 'state');
            gp.label = 'N_C';
        end

        function Nc = evaluateOnDomain(prop, model, state)
            V = model.getVaporIndex();
            sigma = prop.getEvaluatedDependencies(state, 'InterfacialTension');
            mu = prop.getEvaluatedExternals(model, state, 'Viscosity');
            dPhi = prop.getEvaluatedExternals(model, state, 'PhasePotentialDifference');
            if isfield(state, 'condensate') && isfield(state.condensate, 'gasFaceMobility')
                lam = state.condensate.gasFaceMobility;
            else                                              % first step: base curve
                [~, krG] = model.evaluateCondensateRelPerm(value(model.getProp(state, 'so')), value(model.getProp(state, 'sg')), 0);
                lam = model.operators.faceAvg(krG./value(mu{V}));
            end
            v = model.cellSpeed.magnitude(lam.*model.operators.T.*dPhi{V});
            Nc = model.getTwoPhaseFlag(state).*mu{V}.*v./iftFloor(sigma);
        end
    end
end
