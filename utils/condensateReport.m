function r = condensateReport(wellSols, states, schedule, model, pInf)
%Production, productivity index and condensate bank from a simulation
%
% RETURNS struct r with
%   time [day], oilRate, gasRate [m^3/day], cumOil, cumGas [m^3]
%   PI   - (oil + gas rate at surface)/(pInf - bhp) [m^3/day/MPa], SPE-224724 Eq 8
%   condensateVolume - condensate in the reservoir at the end [m^3]
    dt = schedule.step.val(1:numel(wellSols));
    get = @(f) cellfun(@(w) sum([w.(f)]), wellSols(:));
    r.time = cumsum(dt)/day;
    r.oilRate = -get('qOs')*day;  r.gasRate = -get('qGs')*day;
    r.cumOil = sum(r.oilRate.*dt)/day;  r.cumGas = sum(r.gasRate.*dt)/day;
    bhp = cellfun(@(w) w(1).bhp, wellSols(:));
    r.PI = (r.oilRate + r.gasRate)./((pInf - bhp)/mega);
    s = states{end};  two = model.getTwoPhaseFlag(s);
    r.condensateVolume = sum(poreVolume(model.G, model.rock).*s.s(:, model.getLiquidIndex()).*two);
end
