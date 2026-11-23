function subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2_py(optimization_data, mesh, jmax, varargin)
% SHIMOPT_OPTIMIZE_PER_SUBJECT_L2_REG_LAP_RED_V2_PY
% Drop-in, GPU-backed replacement for shimopt_optimize_per_subject_l2_reg_lap_red_v2.m
% -- same inputs, same output format -- except the per-subject fmincon
% solves are replaced by one batched PyTorch/GPU optimization (see
% python_gpu/README.md for the math/algorithm and validation against the
% original MATLAB function).
%
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m is left untouched; this
% is a separate file so you can switch between the CPU/fmincon and
% GPU/PyTorch implementations by just changing which function you call:
%
%   subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2_py( ...
%       shimopt.optimization, shimopt.former_meshes_combined, ...
%       shimopt.coil_design.max_current_density);
%
% Internally this (1) calls shimopt_gpu_export.m to dump the problem to a
% temp .mat file, (2) shells out to python/gpu_presolve.py, and (3) calls
% shimopt_gpu_import.m to read the result back as the same `S x 1` cell
% array of full-length, boundary-zeroed stream function vectors that
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m returns.
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'PythonExecutable'  python with PyTorch (default 'python3', see python_gpu/README.md).
%   'ExtraArgs'         char/string of extra CLI args appended verbatim to
%                       the gpu_presolve.py call, e.g.
%                       '--subjects-per-batch 4 --device cpu'
%   'WorkDir'           directory for the intermediate .mat files (default:
%                       a fresh temp directory, removed afterward unless
%                       'KeepFiles' is true)
%   'KeepFiles'         true/false, keep the intermediate .mat files
%                       instead of deleting them afterward (default false)
%   'Verbose'           true/false, stream gpu_presolve.py's stdout to the
%                       MATLAB console as it runs (default true)
%
% EXAMPLE
%   subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2_py( ...
%       shimopt.optimization, shimopt.former_meshes_combined, ...
%       shimopt.coil_design.max_current_density, ...
%       'ExtraArgs', '--subjects-per-batch 8');

ip = inputParser;
default_python = 'python3';
addParameter(ip, 'PythonExecutable', default_python, @(s) ischar(s) || isstring(s));
addParameter(ip, 'ExtraArgs', '', @(s) ischar(s) || isstring(s));
addParameter(ip, 'WorkDir', '', @(s) ischar(s) || isstring(s));
addParameter(ip, 'KeepFiles', false, @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'Verbose', true, @(x) islogical(x) || isnumeric(x));
parse(ip, varargin{:});
opts = ip.Results;

this_dir   = fileparts(mfilename('fullpath'));
gpu_script = fullfile(fileparts(fileparts(this_dir)), 'python_gpu', 'gpu_presolve.py');
if ~isfile(gpu_script)
    error('shimopt_optimize_per_subject_l2_reg_lap_red_v2_py:MissingScript', ...
        'Could not find gpu_presolve.py at expected location: %s', gpu_script);
end

if strlength(string(opts.WorkDir)) == 0
    work_dir = tempname();
    mkdir(work_dir);
    cleanup_workdir = ~opts.KeepFiles;
else
    work_dir = char(opts.WorkDir);
    if ~isfolder(work_dir), mkdir(work_dir); end
    cleanup_workdir = false; % never auto-delete a user-specified directory
end
cleanupObj = onCleanup(@() cleanup_files(work_dir, cleanup_workdir)); 

in_file  = fullfile(work_dir, 'gpu_presolve_input.mat');
out_file = fullfile(work_dir, 'gpu_presolve_output.mat');

% ---- 1. export the problem (boundary-node reduction + Laplacian
% normalization happen once here, not once per subject) ----
shimopt_gpu_export(optimization_data, mesh, jmax, in_file);

% ---- 2. run the batched GPU presolve ----
% `LD_LIBRARY_PATH=""` avoids MATLAB's bundled shared libraries leaking
% into the python subprocess's dynamic linker search path, which can
% otherwise cause hard-to-diagnose import errors in numpy/torch.
cmd = sprintf('LD_LIBRARY_PATH="" %s -u %s --input %s --output %s %s', ...
    shell_quote(char(opts.PythonExecutable)), shell_quote(gpu_script), ...
    shell_quote(in_file), shell_quote(out_file), char(opts.ExtraArgs));

fprintf("[shimopt_optimize_per_subject_l2_reg_lap_red_v2_py] Running:\n  %s\n", cmd);

if opts.Verbose
    [status, cmdout] = system(cmd, '-echo');
else
    [status, cmdout] = system(cmd);
end

if status ~= 0 && contains(cmdout, "No module named 'torch'")
    error('PyTorch is not installed in "%s": set global_design.python (shimopt_design.m) or python_exe (test_global_gpu.m) to a python with PyTorch, or set global_design.use_gpu = false.', opts.PythonExecutable);
end
if status ~= 0
    if ~opts.Verbose
        fprintf('%s\n', cmdout);
    end
    error('shimopt_optimize_per_subject_l2_reg_lap_red_v2_py:PythonFailed', ...
        'gpu_presolve.py exited with status %d (command: %s)', status, cmd);
end

% ---- 3. import the results back into the standard cell-array format ----
subj_optimal_coils = shimopt_gpu_import(out_file);

end

function q = shell_quote(s)
q = ['"' strrep(s, '"', '\"') '"'];
end

function cleanup_files(work_dir, do_cleanup)
% stop the python GPU process if it is still running (e.g. run interrupted with Ctrl+C), frees the GPU
if isunix
    system(sprintf('pkill -f "[%s]%s" > /dev/null 2>&1', work_dir(1), work_dir(2:end)));
end
if do_cleanup && isfolder(work_dir)
    rmdir(work_dir, 's');
end
end
