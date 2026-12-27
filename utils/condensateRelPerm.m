function [krO, krG] = condensateRelPerm(so, sg, R, varargin)
%Oil and gas relative permeability with a low-IFT (Bond/capillary) effect
%
% SYNOPSIS:
%   [krO, krG] = condensateRelPerm(so, sg, R, 'tau', 4)
%
% PARAMETERS:
%   so, sg - condensate and gas saturation (double or MRST ADI)
%   R      - driving number / its reference, e.g. N_B/N_Bref. No effect for R <= 1
%
% OPTIONS:
%   tau    - delay parameter, T_N = N/tau (default 1)
%   np     - blending exponent, weight N^(1/np) in Eq 7 (default 1)
%   sor    - residual condensate saturation of the base curve (default 0.2)
%   no, ng - Corey exponents of the base curves (default 2)
%   krbO, krbG - own base curves as function handles of so and sg, e.g. from a
%            table. Default is Corey, SPE-224724 Fig 4b:
%            krbO = ((so-sor)/(1-sor))^no, krbG = sg^ng
%   method - 'fixed'  (default) base curve never changes, SPE-224724 Eqs 5-7
%            'moving' base curve uses the reduced residual; Xp is rescaled so
%                     that the residual starts at sor when R = 1
%
% Both methods are continuous at R = 1.
    opt = struct('tau', 1, 'np', 1, 'sor', 0.2, 'no', 2, 'ng', 2, 'krbO', [], 'krbG', [], 'method', 'fixed');
    for i = 1:2:numel(varargin)
        assert(isfield(opt, varargin{i}), 'Unknown option: %s', varargin{i});
        opt.(varargin{i}) = varargin{i+1};
    end
    assert(opt.tau > 0, 'tau must be positive; use R = 0 for no effect');
    N  = 1./max(R, 1);                      % normalized number, 1 = no effect
    Xp = 1 - exp(-N./opt.tau);              % Eq 6
    switch opt.method
        case 'fixed'
            srM = opt.sor.*Xp;  srB = opt.sor;
        case 'moving'
            assert(isempty(opt.krbO), 'method ''moving'' needs the Corey base curve');
            srM = opt.sor.*Xp./(1 - exp(-1/opt.tau));  srB = srM;
        otherwise
            error('Unknown method: %s', opt.method);
    end
    if isempty(opt.krbO), bO = clip((so - srB)./(1 - srB)).^opt.no; else, bO = opt.krbO(so); end
    if isempty(opt.krbG), bG = clip(sg).^opt.ng;                    else, bG = opt.krbG(sg); end
    w = N;  if opt.np ~= 1, w = N.^(1/opt.np); end
    krO = w.*bO + (1 - w).*clip((so - srM)./(1 - srM));       % Eqs 5 and 7
    krG = w.*bG + (1 - w).*clip(sg);
end

function x = clip(x)
    if isa(x, 'ADI')
        out = x.val < 0 | x.val > 1;
        x = x.*(~out) + (x.val > 1);        % zero derivative outside [0, 1]
    else
        x = max(min(x, 1), 0);
    end
end
