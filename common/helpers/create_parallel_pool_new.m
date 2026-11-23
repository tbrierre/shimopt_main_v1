function num_cores = create_parallel_pool_new(num_cores)

p = gcp('nocreate');   % returns [] if no pool

if isempty(p)
    try
        parpool(num_cores);
    catch ME
        warning('Process pool failed (%s), falling back to threads.', ME.identifier);
        parpool('Threads', num_cores);
    end
else
    num_cores = p.NumWorkers;   % reuse existing pool
end

end