% STAGE 8: regularisation weight as in BioRob 2024 (Wreg = 1e-4 instead of 0.01).
% For every participant: unpowered reference Sim2, default and personal optimum
% re-solved with Wreg = 1e-4 (exo mass, tracking, effort, geometry unchanged).
% Initial guesses: Sim2 from the nominal Sim2; controllers from the nominal
% solution of the same controller; fallback = torque continuation from Sim2.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear jobs
cfg = BiExoPaper.config();
cfg.inner.Wreg = 1e-4;
cfg.inner.maxIter = 5000;
idx = BiExoPaper.available(cfg);
O = load(fullfile(cfg.paths.results,'optima.mat'));
outDir = fullfile(cfg.paths.results,'jobs','stage8'); if ~exist(outDir,'dir'), mkdir(outDir); end
mk = @(jid, ctx, kind, theta, X0) struct('jobId', jid, 'ctx', ctx, 'kind', kind, 'cond', 'wreg', 'theta', theta, 'X0', X0, 'startDorsi', NaN, 'noRetry', false);
jobs = struct('jobId',{},'ctx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{},'noRetry',{});
for k = 1:numel(idx)
    P = cfg.participants(idx(k)); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, P.id, 'sim2_unpowered')); ctx.X2 = S2.result.X; clear S2
    igD = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_" + id + "_default.mat");
    if isfile(f), S = load(f); igD = S.result.X; end
    igO = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_cross_opt" + id + "_on_" + id + ".mat");
    if isfile(f), S = load(f); igO = S.result.X; end
    jobs(end+1) = mk(id + "_sim2_wreg", ctx, 'sim2', nan(1,4), ctx.X2); %#ok<SAGROW>
    if id ~= "P1"   % P1 default has never converged with the exo mass
        jobs(end+1) = mk(id + "_default_wreg", ctx, 'ctrl', cfg.theta.default, igD); %#ok<SAGROW>
    end
    jobs(end+1) = mk(id + "_personal_wreg", ctx, 'ctrl', O.thetaP(k,:), igO); %#ok<SAGROW>
end
pool = BiExoPaper.startPool(cfg);
opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
J = jobs(arrayfun(@(j) ~isfile(fullfile(outDir, j.jobId + ".mat")), jobs));
fprintf('[stage8] %d jobs, %d to run (%s)\n', numel(jobs), numel(J), char(datetime('now')));
parfor (k = 1:numel(J), opts)
    out = BiExoPaper.sensJob(cfg, J(k).ctx, J(k), fullfile(outDir, J(k).jobId + ".mat"));
    send(q, sprintf('  %-24s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
T = BiExoPaper.collectJobs(outDir);
writetable(splitvars(T), fullfile(cfg.paths.results, 'analysis', 'stage8_results.csv'));
disp('STAGE8 DONE')
