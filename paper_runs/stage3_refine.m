% STAGE 3: local BO refinement, warm-started from stage 2.
%   (a) personal BO, 7 participants in parallel (one per worker), +40 evaluations each
%   (b) group BO (one controller for all), +30 evaluations x 7 participants
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config();
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants;
fprintf('Stage 3 participants: %s\n', strjoin({P.id}, ', '));
for k = 1:numel(P), ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
T = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
T = T(T.trackCond == "unpowered", :);
jobDir = fullfile(cfg.paths.results,'jobs','stage3');
if ~exist(jobDir,'dir'), mkdir(jobDir); end
pool = BiExoPaper.startPool(cfg);

%% (a) personal
F = parallel.FevalFuture.empty;
for i = 1:numel(P)
    Ti = T(T.participant == string(P(i).id), :);
    F(i) = parfeval(pool, @BiExoPaper.boPersonal, 1, cfg, ctxs(i), Ti.theta, Ti.metCost, cfg.bo.extraEvalsPersonal, jobDir);
end
personal = cell(numel(P),1);
for i = 1:numel(P)
    try
        personal{i} = fetchOutputs(F(i));
        fprintf('[personal %s] done: best %.4f\n', P(i).id, personal{i}.bestCost);
    catch ME
        fprintf('[personal %s] FAILED: %s\n', P(i).id, ME.message);
        personal{i} = struct('id', P(i).id, 'error', ME.message);
    end
end
save(fullfile(cfg.paths.results,'stage3_personal.mat'), 'personal');

%% (b) group
keys = unique(erase(T.jobId, ctxs(1).id + "_"));   % design point keys shared across participants
keys = keys(~startsWith(keys, "P"));               % drop any participant-prefixed leftovers
if strcmp(cfg.theta.param, 'timing'), keys = keys(keys ~= "default"); end   % v3: default theta is participant-specific
Xg = zeros(0,numel(cfg.theta.lb)); Yg = zeros(0, numel(P));
for k = 1:numel(keys)
    row = nan(1, numel(P)); th = [];
    for i = 1:numel(P)
        r = T(T.jobId == string(P(i).id) + "_" + keys(k), :);
        if ~isempty(r), row(i) = r.metCost(1); th = r.theta(1,:); end
    end
    if ~isempty(th), Xg(end+1,:) = th; Yg(end+1,:) = row; end %#ok<SAGROW>
end
group = BiExoPaper.boGroup(cfg, ctxs, Xg, Yg, cfg.bo.extraEvalsGroup, jobDir);
save(fullfile(cfg.paths.results,'stage3_group.mat'), 'group', 'Xg', 'Yg', 'keys');
disp('STAGE3 DONE')
