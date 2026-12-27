classdef CondensateRelativePermeability < BaseRelativePermeability
%Condensate and gas relative permeability that depend on the driving ratio
    methods
        function gp = CondensateRelativePermeability(model, varargin)
            gp@BaseRelativePermeability(model, varargin{:});
            gp = gp.dependsOn('DrivingRatio');
        end

        function kr = evaluateOnDomain(prop, model, state)
            [so, sg] = model.getProps(state, 'so', 'sg');
            R = prop.getEvaluatedDependencies(state, 'DrivingRatio');
            kr = cell(1, 2);
            [kr{model.getLiquidIndex()}, kr{model.getVaporIndex()}] = model.evaluateCondensateRelPerm(so, sg, R);
        end
    end
end
