function pool = startPool(cfg)
%STARTPOOL Process pool with the repository on every worker's path.
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('Processes', cfg.nWorkers);
end
p = genpath(cfg.paths.repo);
parfevalOnAll(pool, @addpath, 0, p);
parfevalOnAll(pool, @warning, 0, 'off', 'all');
parfevalOnAll(pool, @setenv, 0, 'BIEXO_VARIANT', getenv('BIEXO_VARIANT'));   % workers use the same config variant
end
