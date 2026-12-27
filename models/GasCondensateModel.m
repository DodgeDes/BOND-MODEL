classdef GasCondensateModel < GenericOverallCompositionModel
%Compositional gas condensate model with Bond/capillary/trapping number effects
%
% SYNOPSIS:
%   model = GasCondensateModel(G, rock, fluid, mixture)
%   model = GasCondensateModel(G, rock, fluid, mixture, 'rule', 'bond', 'tau', 2)
%
% DESCRIPTION:
%   Relative permeability moves from the base (Corey) curve towards straight
%   miscible lines when interfacial tension is low:
%       kr = w*krb + (1 - w)*krm,  w = N^(1/np),  N = min(1, 1/R)
%   R is the driving ratio, set by 'rule' (see drivingRatio). All numbers are
%   computed by the solver as state functions: InterfacialTension, BondNumber,
%   CapillaryNumber, TrappingNumber and DrivingRatio.
%   Every converged state holds them in state.condensate.
%
% OPTIONS (besides those of GenericOverallCompositionModel):
%   rule     - 'larger' (default), 'sum', 'pope', 'bond', 'capillary', 'none'
%   tau      - delay in phase separation, T_N = N/tau (default 1)
%   NbRef    - reference Bond number (default 3e-6)
%   NcRef    - reference capillary number (default 6e-5, PROVISIONAL)
%   np       - blending exponent (default 1)
%   ift      - 'parachor' (default) or struct with fields p [Pa], sigma [N/m]
%   parachor - one value per component; default from molar mass
%   relperm  - extra options for condensateRelPerm, e.g. {'sor', 0.15}
%   coupling - 'implicit' (default) numbers and derivatives in every iteration
%              'iterate'  numbers in every iteration, no derivatives
%              'lagged'   numbers from the last converged step (as main.m)
%
% NOTE: two hydrocarbon phases only (oil = condensate, gas). No water.
    properties
        rule = 'larger'
        tau = 1
        NbRef = 3e-6
        NcRef = 6e-5
        np = 1
        ift = 'parachor'
        parachor = []
        relperm = {}
        coupling = 'implicit'
        gravityConstant = 9.80665
        cellSpeed   % Operators that turn face values into cell magnitudes
    end

    methods
        function model = GasCondensateModel(G, rock, fluid, mixture, varargin)
            own = {'rule','tau','NbRef','NcRef','np','ift','parachor','relperm','coupling','gravityConstant'};
            isOwn = false(1, numel(varargin));
            for i = 1:2:numel(varargin)
                isOwn([i, i+1]) = any(strcmp(varargin{i}, own));
            end
            mine = varargin(isOwn);
            model = model@GenericOverallCompositionModel(G, rock, fluid, mixture, 'water', false, varargin{~isOwn});
            for i = 1:2:numel(mine), model.(mine{i}) = mine{i+1}; end
            assert(~model.water, 'GasCondensateModel supports oil and gas only.');
            assert(any(strcmp(model.coupling, {'implicit','iterate','lagged'})), 'Unknown coupling: %s', model.coupling);
            assert(any(strcmp(model.rule, {'larger','sum','pope','bond','capillary','none'})), 'Unknown rule: %s', model.rule);
            assert(model.tau > 0 && model.np > 0 && model.NbRef > 0 && model.NcRef > 0, 'tau, np, NbRef and NcRef must be positive.');
            if isempty(model.parachor)
                model.parachor = defaultParachors(model.EOSModel.CompositionalMixture.molarMass);
            end
            model.cellSpeed = cellSpeedOperator(model.G, model.operators);
            model.OutputStateFunctions = {'ComponentTotalMass', 'Density', 'Viscosity'};
        end

        function model = setupStateFunctionGroupings(model, varargin)
            model = setupStateFunctionGroupings@GenericOverallCompositionModel(model, varargin{:});
            fp = model.FlowPropertyFunctions;
            fp = fp.setStateFunction('InterfacialTension', InterfacialTension(model));
            fp = fp.setStateFunction('BondNumber',         BondNumber(model));
            fp = fp.setStateFunction('CapillaryNumber',    CapillaryNumberCondensate(model));
            fp = fp.setStateFunction('TrappingNumber',     TrappingNumber(model));
            fp = fp.setStateFunction('DrivingRatio',       DrivingRatio(model));
            fp = fp.setStateFunction('RelativePermeability', CondensateRelativePermeability(model));
            model.FlowPropertyFunctions = fp;
        end

        function [krO, krG] = evaluateCondensateRelPerm(model, so, sg, R)
            [krO, krG] = condensateRelPerm(so, sg, R, 'tau', model.tau, 'np', model.np, model.relperm{:});
        end

        function R = combineNumbers(model, Nb, Nc, Nt)
            R = drivingRatio(Nb, Nc, Nt, 'rule', model.rule, 'NbRef', model.NbRef, 'NcRef', model.NcRef);
        end

        function [state, report] = updateAfterConvergence(model, state0, state, dt, forces)
            [state, report] = updateAfterConvergence@GenericOverallCompositionModel(model, state0, state, dt, forces);
            % Gas mobility on the faces in the step just solved: gives the real
            % Darcy gas velocity for the capillary number
            mob = model.getProp(state, 'FaceMobility');
            clean = model.reduceState(state, true);
            clean.condensate.gasFaceMobility = value(mob{model.getVaporIndex()});
            [sigma, Nb, Nc, Nt] = model.getProps(clean, 'InterfacialTension', 'BondNumber', 'CapillaryNumber', 'TrappingNumber');
            c = clean.condensate;
            c.IFT = value(sigma); c.BondNumber = value(Nb); c.CapillaryNumber = value(Nc); c.TrappingNumber = value(Nt);
            R = model.combineNumbers(c.BondNumber, c.CapillaryNumber, c.TrappingNumber);
            c.DrivingRatio = R.*ones(model.G.cells.num, 1);
            state.condensate = c;
        end
    end
end
