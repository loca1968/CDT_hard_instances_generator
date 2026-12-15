function setup_path()
%SETUP_PATH  Adds the folders of this repository to the MATLAB path.
%
%   setup_path
%
% Run it once per MATLAB session, from the root of the repository, before
% calling cdt_bounds or any of the scripts under experiments/.

here = fileparts(mfilename('fullpath'));
addpath(here);
addpath(genpath(fullfile(here,'src')));
addpath(fullfile(here,'data'));
addpath(fullfile(here,'analysis'));
addpath(fullfile(here,'experiments'));

fprintf('path set for %s\n', here);

% ---- dependencies, reported but not enforced ---------------------------
has = @(f) ~isempty(which(f));
fprintf('\ndependencies:\n');
report('fmincon  (Optimization Toolbox)', has('fmincon'));
report('YALMIP                         ', has('sdpvar'));
report('Mosek    (via YALMIP)          ', has('mosekopt'));
report('SNOPT    (optional, see below) ', has('snopt'));
fprintf(['\nSNOPT is needed only with opts.elleMode = ''snopt'', the setting that\n' ...
         'reproduces the runs of the paper. Set opts.elleMode = ''trs'' to compute\n' ...
         'the same quantity exactly, with no external solver.\n']);
end

function report(name, ok)
if ok, s = 'found'; else, s = 'NOT found'; end
fprintf('  %s  %s\n', name, s);
end
