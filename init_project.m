function init_project()
    root = fileparts(mfilename('fullpath'));

    addpath(root);
    addpath(genpath(fullfile(root, 'hoi')));
    addpath(genpath(fullfile(root, 'spectral_structure')));
    addpath(genpath(fullfile(root, 'joint_structure')));
end