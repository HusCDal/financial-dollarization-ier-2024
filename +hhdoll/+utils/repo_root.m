function root = repo_root()
% REPO_ROOT Return absolute path to the repository root directory.
%
% Purpose:
%   Dynamically resolves the repository root relative to this package file
%   so all scripts and functions avoid hardcoded machine paths.
%
% Inputs:
%   None.
%
% Outputs:
%   root [char] - Absolute path to the repository root directory.

    this_file = mfilename('fullpath');
    utils_dir = fileparts(this_file);      % .../+hhdoll/+utils
    pkg_dir   = fileparts(utils_dir);      % .../+hhdoll
    root      = fileparts(pkg_dir);        % repository root
end
