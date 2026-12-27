function R = drivingRatio(Nb, Nc, Nt, varargin)
%Combine Bond, capillary and trapping numbers into one ratio for condensateRelPerm
%
% SYNOPSIS:
%   R = drivingRatio(Nb, Nc, Nt, 'rule', 'larger', 'NbRef', 3e-6, 'NcRef', 6e-5)
%
% PARAMETERS:
%   Nb - Bond number,            drho*g*K/sigma
%   Nc - capillary number,       mu_g*v_g/sigma (Darcy velocity)
%   Nt - Pope trapping number,   |K*(grad(Phi) + g*drho*grad(D))|/sigma
%        Numbers that the chosen rule does not use may be [].
%
% OPTIONS:
%   rule  - 'larger' (default) max(Nb/NbRef, Nc/NcRef)
%           'sum'              Nb/NbRef + Nc/NcRef
%           'bond', 'capillary', 'pope' (Nt/NcRef), 'none'
%   NbRef - reference Bond number (default 3e-6, SPE-224724)
%   NcRef - reference capillary number (default 6e-5). PROVISIONAL: example
%           value from the tNavigator manual, not measured for any given rock.
    opt = struct('rule', 'larger', 'NbRef', 3e-6, 'NcRef', 6e-5);
    for i = 1:2:numel(varargin)
        assert(isfield(opt, varargin{i}), 'Unknown option: %s', varargin{i});
        opt.(varargin{i}) = varargin{i+1};
    end
    switch opt.rule
        case 'larger',    R = max(Nb./opt.NbRef, Nc./opt.NcRef);
        case 'sum',       R = Nb./opt.NbRef + Nc./opt.NcRef;
        case 'bond',      R = Nb./opt.NbRef;
        case 'capillary', R = Nc./opt.NcRef;
        case 'pope',      R = Nt./opt.NcRef;
        case 'none',      R = 0;
        otherwise,        error('Unknown rule: %s', opt.rule);
    end
end
