function setup_paths()
%SETUP_PATHS  Add the folders of this code to the MATLAB path.
%
%   SETUP_PATHS adds the general tools and every folder directly under
%   examples/. The subfolders of an example, such as its experiments and dev
%   folders, stay off the path. The change lasts for the MATLAB session.
%
%   YALMIP, MOSEK and Gurobi are installed separately. This function does not
%   add them, but it warns when it cannot find them.
%
%   Example
%       setup_paths
%       which sos_one_step_lower_bound

root = fileparts(mfilename('fullpath'));
folders = {fullfile(root, 'common'), ...
           fullfile(root, 'one_step_lower_bound'), ...
           fullfile(root, 'fcs_mpc'), ...
           fullfile(root, 'switching_law'), ...
           fullfile(root, 'closed_loop'), ...
           fullfile(root, 'check_controlled_invariant')};

% Every example folder, without its subfolders.
examples = dir(fullfile(root, 'examples'));
for k = 1:numel(examples)
    if examples(k).isdir && ~startsWith(examples(k).name, '.')
        folders{end+1} = fullfile(root, 'examples', examples(k).name); %#ok<AGROW>
    end
end
addpath(folders{:});

need = {'sdpvar', 'YALMIP'; 'mosekopt', 'MOSEK'; 'gurobi', 'Gurobi'};
for k = 1:size(need, 1)
    if isempty(which(need{k, 1}))
        warning('setup_paths:missing', ...
                '%s not found on the path (no ''%s''). Add it before running the code.', ...
                need{k, 2}, need{k, 1});
    end
end
end
