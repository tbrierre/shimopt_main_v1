function [basis_x, basis_y, basis_z] = shimopt_target_points_wire_paths_py(field_target_points, coil_channels, gl_numpoints, varargin)
% SHIMOPT_TARGET_POINTS_WIRE_PATHS_PY
% Drop-in, GPU-backed replacement for shimopt_target_points_wire_paths.m
% -- same inputs, same outputs -- except the per-channel/per-segment
% Biot-Savart loop is replaced by one batched PyTorch/GPU computation
% (see python_gpu/README.md).
%
% shimopt_target_points_wire_paths.m is left untouched; this is a
% separate file so you can switch between the two by just changing which
% function you call:
%
%   [basis_x, basis_y, basis_z] = shimopt_target_points_wire_paths_py( ...
%       tarpts, coil_data.coil, 3);
%
% This is where the "code is very long" for wire patterns with a lot of
% channels (e.g. 1-1-32) comes from: shimopt_target_points_wire_paths.m
% loops over every channel and every wire segment within it, one
% Biot-Savart quadrature call at a time. Here, ALL segments of ALL
% channels are flattened and every (segment, quadrature point, target
% point) contribution is computed as one batched GPU tensor operation,
% chunked only over target points to bound GPU memory.
%
% OPTIONAL NAME-VALUE ARGUMENTS (same defaults/meaning as
% shimopt_optimize_per_subject_l2_reg_lap_red_v2_py.m)
%   'PythonExecutable'  default: 'python3' (default python3).
%   'ExtraArgs'         extra CLI args passed to wire_path_basis.py, e.g.
%                       '--target-chunk-size 2048 --dtype float32'
%   'WorkDir'           dir for intermediate .mat files (default: fresh
%                       temp dir, removed afterward unless 'KeepFiles')
%   'KeepFiles'         keep intermediate .mat files (default false)
%   'Verbose'           stream python's stdout to the console (default true)

ip = inputParser;
default_python = 'python3';
addParameter(ip, 'PythonExecutable', default_python, @(s) ischar(s) || isstring(s));
addParameter(ip, 'ExtraArgs', '', @(s) ischar(s) || isstring(s));
addParameter(ip, 'WorkDir', '', @(s) ischar(s) || isstring(s));
addParameter(ip, 'KeepFiles', false, @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'Verbose', true, @(x) islogical(x) || isnumeric(x));
parse(ip, varargin{:});
opts = ip.Results;

if(~exist('gl_numpoints','var') || isempty(gl_numpoints)), gl_numpoints = 5; end

this_dir   = fileparts(mfilename('fullpath'));
py_script  = fullfile(fileparts(fileparts(this_dir)), 'python_gpu', 'wire_path_basis.py');
if ~isfile(py_script)
    error('shimopt_target_points_wire_paths_py:MissingScript', ...
        'Could not find wire_path_basis.py at expected location: %s', py_script);
end

if strlength(string(opts.WorkDir)) == 0
    work_dir = tempname();
    mkdir(work_dir);
    cleanup_workdir = ~opts.KeepFiles;
else
    work_dir = char(opts.WorkDir);
    if ~isfolder(work_dir), mkdir(work_dir); end
    cleanup_workdir = false;
end
cleanupObj = onCleanup(@() cleanup_files(work_dir, cleanup_workdir)); %#ok<NASGU>

in_file  = fullfile(work_dir, 'wire_basis_input.mat');
out_file = fullfile(work_dir, 'wire_basis_output.mat');

% ---- 1. flatten all channels' wire segments into one list, tagged with
% a (1-based) channel index per segment ----
num_channels = length(coil_channels);
seg_start  = cell(num_channels, 1);
seg_end    = cell(num_channels, 1);
seg_chan   = cell(num_channels, 1);
for c = 1:num_channels
    ns = size(coil_channels(c).wire_segment_start, 1);
    seg_start{c} = coil_channels(c).wire_segment_start;
    seg_end{c}   = coil_channels(c).wire_segment_end;
    seg_chan{c}  = c * ones(ns, 1);
end
seg_start = vertcat(seg_start{:});
seg_end   = vertcat(seg_end{:});
seg_channel = vertcat(seg_chan{:});

target_points = field_target_points; %#ok<NASGU>
save(in_file, 'target_points', 'seg_start', 'seg_end', 'seg_channel', ...
    'num_channels', 'gl_numpoints', '-v7');

% ---- 2. run the batched GPU computation ----
cmd = sprintf('LD_LIBRARY_PATH="" %s -u %s --input %s --output %s %s', ...
    shell_quote(char(opts.PythonExecutable)), shell_quote(py_script), ...
    shell_quote(in_file), shell_quote(out_file), char(opts.ExtraArgs));

fprintf("[shimopt_target_points_wire_paths_py] Running:\n  %s\n", cmd);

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
    error('shimopt_target_points_wire_paths_py:PythonFailed', ...
        'wire_path_basis.py exited with status %d (command: %s)', status, cmd);
end

% ---- 3. import results ----
out = load(out_file, 'basis_x', 'basis_y', 'basis_z');
basis_x = out.basis_x;
basis_y = out.basis_y;
basis_z = out.basis_z;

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
