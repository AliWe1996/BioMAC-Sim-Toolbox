function idx = available(cfg)
%AVAILABLE Indices of participants with an inner-loop initial guess (Sim3 or fallback).
P = cfg.participants;
if isfield(cfg.inner,'musSDLevel') && cfg.inner.musSDLevel > 0
    % v3mus: the randomised-muscle Sim2 must exist (it defines the reference and the angles)
    idx = find(arrayfun(@(p) isfile(fullfile(cfg.paths.results, p.id, 'sim2_unpowered.mat')), P));
    return
end
idx = find(arrayfun(@(p) isfile(fullfile(cfg.paths.results, p.id, 'sim3_powered_default.mat')) || ...
                         isfile(fullfile(cfg.paths.results, p.id, 'ig_default_unpowered.mat')) || ...
                         isfile(fullfile(cfg.paths.results, p.id, 'ig_inner.mat')) || ...
                         isfile(fullfile(cfg.paths.results, p.id, 'sim2_unpowered.mat')), P));
end
