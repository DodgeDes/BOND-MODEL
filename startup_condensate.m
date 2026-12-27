function startup_condensate(mrstDir)
%Start MRST and load the gas-condensate module
%   startup_condensate()          uses MRST-2026a in the Documents folder
%   startup_condensate(mrstDir)   uses another MRST folder
    here = fileparts(mfilename('fullpath'));
    if isempty(which('mrstModule'))
        if nargin < 1, mrstDir = fullfile(getenv('HOME'), 'Documents', 'MRST-2026a'); end
        assert(isfile(fullfile(mrstDir, 'startup.m')), ['MRST was not found in %s. ', ...
            'Use startup_condensate(''path/to/MRST'').'], mrstDir);
        run(fullfile(mrstDir, 'startup.m'));
    end
    mrstPath('register', 'gas-condensate', here);
    mrstModule add compositional ad-core ad-props linearsolvers gas-condensate
end
