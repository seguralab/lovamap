
% Get current OS
isMac = ismac;
isWindows = ispc;
isLinux = isunix && ~ismac;

% Common flags
commonFlags = {
    'CXXOPTIMFLAGS=-O3 -fwrapv -DNDEBUG', ...
    'CXXDEBUGFLAGS=', ...
    '-I./include', ...
    './sssr_mex.cpp'
};

if isMac
    % macOS-specific rpath fix
    if strcmp(computer, 'MACA64')
        macArch = 'maca64';   % Apple Silicon
    else
        macArch = 'maci64';   % Intel
    end
    engineLibPath = fullfile(matlabroot, 'extern', 'bin', macArch);
    mex('-silent', ...
        commonFlags{:}, ...
        ['-L' engineLibPath], ...
        '-lMatlabEngine', ...
        '-lMatlabDataArray', ...
        ['LDFLAGS=$LDFLAGS -Wl,-rpath,' engineLibPath]);
elseif isWindows
    % Windows (assumes MinGW)
    mex('-silent', ...
        commonFlags{:});
elseif isLinux
    % Linux
    mex('-silent', ...
        commonFlags{:});
else
    error('Unsupported OS for MEX compilation.');
end