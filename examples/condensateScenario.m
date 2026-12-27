function [opt, info] = condensateScenario(name)
%Pressures and run length for the example scenarios (same reservoir and fluid)
%   'highViscous'    29.0 to 22.0 MPa, large drawdown, the case of SPE-224724
%   'bondHigh'       27.3 to 26.8 MPa, small drawdown just below the dew point (low IFT)
%   'lowViscous'     27.1 to 27.0 MPa, very small drawdown, low IFT
%   'capillaryForce' 22.0 to 21.5 MPa, small drawdown far below the dew point (high IFT)
%   opt goes to setupSPE224724. All use the IFT table and g = 9.8 of the original main.m.
    switch name
        case 'highViscous',    v = {29.0e6, 22.0e6, 0.25, 200, 'High viscous force'};
        case 'bondHigh',       v = {27.3e6, 26.8e6, 5,    100, 'High Bond effect'};
        case 'lowViscous',     v = {27.1e6, 27.0e6, 5,    100, 'Low viscous force'};
        case 'capillaryForce', v = {22.0e6, 21.5e6, 5,    100, 'Capillary force dominates'};
        otherwise, error('Unknown scenario: %s', name);
    end
    opt = {'pBoundary', v{1}, 'pWell', v{2}, 'stepDays', v{3}, 'ift', 'table', 'gravityConstant', 9.8};
    info = struct('steps', v{4}, 'title', sprintf('%s (%.1f to %.1f MPa)', v{5}, v{1}/1e6, v{2}/1e6));
end
