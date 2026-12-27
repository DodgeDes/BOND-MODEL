classdef DrivingRatio < StateFunction
%Combined ratio R that drives the relative permeability change (R <= 1: no effect)
    methods
        function gp = DrivingRatio(model, varargin)
            gp@StateFunction(model, varargin{:});
            if ~strcmp(model.coupling, 'lagged')
                need = {};
                if any(strcmp(model.rule, {'larger','sum','bond'})),      need{end+1} = 'BondNumber'; end
                if any(strcmp(model.rule, {'larger','sum','capillary'})), need{end+1} = 'CapillaryNumber'; end
                if strcmp(model.rule, 'pope'),                            need{end+1} = 'TrappingNumber'; end
                if ~isempty(need), gp = gp.dependsOn(need); end
            end
            gp.label = 'R';
        end

        function R = evaluateOnDomain(prop, model, state)
            nc = model.G.cells.num;
            if strcmp(model.rule, 'none')
                R = zeros(nc, 1);
            elseif strcmp(model.coupling, 'lagged')
                R = zeros(nc, 1);
                if isfield(state, 'condensate') && isfield(state.condensate, 'DrivingRatio')
                    R = state.condensate.DrivingRatio;
                end
            else
                [Nb, Nc, Nt] = deal([]);
                d = prop.dependencies;
                if any(strcmp(d, 'BondNumber')),      Nb = prop.getEvaluatedDependencies(state, 'BondNumber'); end
                if any(strcmp(d, 'CapillaryNumber')), Nc = prop.getEvaluatedDependencies(state, 'CapillaryNumber'); end
                if any(strcmp(d, 'TrappingNumber')),  Nt = prop.getEvaluatedDependencies(state, 'TrappingNumber'); end
                R = model.combineNumbers(Nb, Nc, Nt);
                if strcmp(model.coupling, 'iterate'), R = value(R); end
            end
        end
    end
end
