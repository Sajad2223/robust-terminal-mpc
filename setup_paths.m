function setup_paths()
%SETUP_PATHS Add all project folders and third-party tools to the MATLAB path.
%   Run once per session before any other script.

root = fileparts(mfilename('fullpath'));

addpath(fullfile(root, 'model'));
addpath(fullfile(root, 'synthesis'));
addpath(fullfile(root, 'baselines'));
addpath(fullfile(root, 'supervisor'));
addpath(fullfile(root, 'mpc'));
addpath(fullfile(root, 'experiments'));
addpath(fullfile(root, 'tests'));
addpath(fullfile(root, 'results'));
addpath(fullfile(root, 'plots'));

% Third party: YALMIP
yalmip_root = fullfile(root, 'third_party', 'YALMIP');
addpath(yalmip_root);
addpath(fullfile(yalmip_root, 'extras'));
addpath(fullfile(yalmip_root, 'solvers'));
addpath(fullfile(yalmip_root, 'modules'));
addpath(fullfile(yalmip_root, 'modules', 'parametric'));
addpath(fullfile(yalmip_root, 'modules', 'moment'));
addpath(fullfile(yalmip_root, 'modules', 'global'));
addpath(fullfile(yalmip_root, 'modules', 'sos'));
addpath(fullfile(yalmip_root, 'operators'));

% Third party: SeDuMi
addpath(fullfile(root, 'third_party', 'sedumi'));

% CasADi (installed in user Documents)
casadi_path = fullfile(getenv('HOME'), 'Documents', ...
    'casadi-3.7.0-osx_arm64-matlab2018b');
if exist(casadi_path, 'dir')
    addpath(casadi_path);
else
    warning('setup_paths:casadi', 'CasADi not found at %s', casadi_path);
end

end
