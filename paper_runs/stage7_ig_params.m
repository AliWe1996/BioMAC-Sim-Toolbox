% STAGE 7: BioRob-2024-style checks (user request 2026-10-28)
%  (A) Initial guess: default and personal optimum solved from the unpowered
%      baseline simulation Sim2 (BioRob chain) instead of the powered-default
%      Sim3 solution used in stages 2-4.
%  (B) Randomised musculoskeletal parameters: 4 extra parameter sets per
%      participant (SD 10% of nominal; fmax, lceopt, width, L0, moment arms,
%      kPEE, umax, vmax, tact, tdeact, gmax, arel), each with its own Sim2,
%      default and personal-optimum solve. Controller solves start from the
%      nominal-model solution of the same controller; fallback = torque
%      continuation from that set's Sim2.
% maxIter is raised to 5000 for this stage (BioRob used 40000); every job is
% scheduled individually (SubrangeSize 1) so slow P1 solves do not block others.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs jobs
cfg = BiExoPaper.config();
cfg.inner.maxIter = 5000;
nSets = 4; sdLevel = 0.10;
idx = BiExoPaper.available(cfg);
O = load(fullfile(cfg.paths.results,'optima.mat'));
outA = fullfile(cfg.paths.results,'jobs','stage7a'); if ~exist(outA,'dir'), mkdir(outA); end
outB = fullfile(cfg.paths.results,'jobs','stage7b'); if ~exist(outB,'dir'), mkdir(outB); end
mk = @(jid, ctx, kind, cond, theta, X0) struct('jobId', jid, 'ctx', ctx, 'kind', kind, 'cond', cond, 'theta', theta, 'X0', X0, 'startDorsi', NaN, 'noRetry', false);
jobsA = struct('jobId',{},'ctx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{},'noRetry',{});
setInfo = struct('id',{},'set',{},'SD',{});
base = struct();
for k = 1:numel(idx)
    P = cfg.participants(idx(k)); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, P.id, 'sim2_unpowered')); X2 = S2.result.X; clear S2
    ctx.X2 = X2; ctx.musSD = [];
    igD = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_" + id + "_default.mat");
    if isfile(f), S = load(f); igD = S.result.X; end
    igO = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_cross_opt" + id + "_on_" + id + ".mat");
    if isfile(f), S = load(f); igO = S.result.X; end
    base.(char(id)) = struct('ctx', ctx, 'igD', igD, 'igO', igO, 'thetaO', O.thetaP(k,:));
    % (A) IG = Sim2
    jobsA(end+1) = mk(id + "_default_igSim2",  ctx, 'ctrl', 'igSim2', cfg.theta.default, X2); %#ok<SAGROW>
    jobsA(end+1) = mk(id + "_personal_igSim2", ctx, 'ctrl', 'igSim2', O.thetaP(k,:),     X2); %#ok<SAGROW>
    % (B) randomised Sim2 per set
    for s = 1:nSets
        rng(1000*P.num + s, 'twister');
        SD = sdLevel*randn(14,8);
        setInfo(end+1) = struct('id', id, 'set', s, 'SD', SD); %#ok<SAGROW>
        c = ctx; c.musSD = SD;
        jobsA(end+1) = mk(id + "_sim2_rand" + s, c, 'sim2', "rand" + s, nan(1,4), X2); %#ok<SAGROW>
    end
end
save(fullfile(cfg.paths.results,'analysis','stage7_sets.mat'), 'setInfo', 'sdLevel');
pool = BiExoPaper.startPool(cfg);
opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
% (B) controller jobs on randomised sets
jobsB = struct('jobId',{},'ctx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{},'noRetry',{});
for i = 1:numel(setInfo)
    id = setInfo(i).id; s = setInfo(i).set; b = base.(char(id));
    f = fullfile(cfg.paths.results, char(id), "sens_" + id + "_sim2_rand" + s + ".mat");
    if ~isfile(f), fprintf('[%s] set %d: Sim2 not converged, skipping\n', id, s); continue; end
    S = load(f); c = b.ctx; c.musSD = setInfo(i).SD; c.X2 = S.result.X; clear S
    if id ~= "P1"   % P1 default has never converged with the exo mass (no nominal solution to compare)
        jobsB(end+1) = mk(id + "_default_rand" + s,  c, 'ctrl', "rand" + s, cfg.theta.default, b.igD); %#ok<SAGROW>
    end
    jobsB(end+1) = mk(id + "_personal_rand" + s, c, 'ctrl', "rand" + s, b.thetaO,          b.igO); %#ok<SAGROW>
end
J = jobsB(arrayfun(@(j) ~isfile(fullfile(outB, j.jobId + ".mat")), jobsB));
fprintf('[stage7B] %d jobs, %d to run (%s)\n', numel(jobsB), numel(J), char(datetime('now')));
parfor (k = 1:numel(J), opts)
    out = BiExoPaper.sensJob(cfg, J(k).ctx, J(k), fullfile(outB, J(k).jobId + ".mat"));
    send(q, sprintf('  %-26s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
% remaining (A) jobs last: P1 from Sim2 is very slow and gets no continuation retry
for k = 1:numel(jobsA), jobsA(k).noRetry = (jobsA(k).kind == "ctrl") && startsWith(jobsA(k).jobId, "P1"); end
jobsA = jobsA(~strcmp([jobsA.jobId], "P1_default_igSim2"));   % same reason as above
J = jobsA(arrayfun(@(j) ~isfile(fullfile(outA, j.jobId + ".mat")), jobsA));
fprintf('[stage7A] %d jobs, %d to run (%s)\n', numel(jobsA), numel(J), char(datetime('now')));
parfor (k = 1:numel(J), opts)
    out = BiExoPaper.sensJob(cfg, J(k).ctx, J(k), fullfile(outA, J(k).jobId + ".mat"));
    send(q, sprintf('  %-26s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
T = [BiExoPaper.collectJobs(outA); BiExoPaper.collectJobs(outB)];
writetable(splitvars(T), fullfile(cfg.paths.results, 'analysis', 'stage7_results.csv'));
disp('STAGE7 DONE')
