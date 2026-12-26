% STAGE 10: BioRob-style inner simulation on the thesis cohort, with exo mass.
%   tracking normalised by SD (data/ExoBilevel_sd, as the BioRob tracking files)
%   + Wreg = 1e-4 (BioRob) + exo mass 0.7 kg shank + 0.7 kg foot per leg.
% Sim2, default and personal optimum per participant. Controller geometry from the
% nominal Sim2 (as in stages 6-9, for comparability). Sim2 IG = stage-9 SD Sim2;
% controller IG = nominal solution of the same controller; fallback = torque
% continuation from Sim2.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear jobs
cfg = BiExoPaper.config();
cfg.inner.Wreg = 1e-4; cfg.inner.maxIter = 5000;
cfg.paths.data = fullfile(R,'data','ExoBilevel_sd');
idx = BiExoPaper.available(cfg);
O = load(fullfile(cfg.paths.results,'optima.mat'));
outDir = fullfile(cfg.paths.results,'jobs','stage10'); if ~exist(outDir,'dir'), mkdir(outDir); end
mk = @(jid, ctx, kind, theta, X0) struct('jobId', jid, 'ctx', ctx, 'kind', kind, 'cond', 'bioStyle', 'theta', theta, 'X0', X0, 'startDorsi', NaN, 'noRetry', false);
jobs = struct('jobId',{},'ctx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{},'noRetry',{});
for k = 1:numel(idx)
    P = cfg.participants(idx(k)); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, P.id, 'sim2_unpowered')); ctx.X2 = S2.result.X; clear S2
    f = fullfile(cfg.paths.results, P.id, "sens_" + id + "_sim2_thesisSD.mat");
    X2sd = ctx.X2; if isfile(f), S = load(f); X2sd = S.result.X; clear S, end
    igD = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_" + id + "_default.mat"); if isfile(f), S = load(f); igD = S.result.X; end
    igO = ctx.X0; f = fullfile(cfg.paths.results, P.id, "res_cross_opt" + id + "_on_" + id + ".mat"); if isfile(f), S = load(f); igO = S.result.X; end
    ctx.X2 = X2sd;   % continuation fallback starts from the SD-tracking Sim2
    jobs(end+1) = mk(id + "_sim2_bioStyle", ctx, 'sim2', nan(1,4), X2sd); %#ok<SAGROW>
    if id ~= "P1", jobs(end+1) = mk(id + "_default_bioStyle", ctx, 'ctrl', cfg.theta.default, igD); end %#ok<SAGROW>
    jobs(end+1) = mk(id + "_personal_bioStyle", ctx, 'ctrl', O.thetaP(k,:), igO); %#ok<SAGROW>
end
pool = BiExoPaper.startPool(cfg);
opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
J = jobs(arrayfun(@(j) ~isfile(fullfile(outDir, j.jobId + ".mat")), jobs));
fprintf('[stage10] %d jobs, %d to run (%s)\n', numel(jobs), numel(J), char(datetime('now')));
parfor (k = 1:numel(J), opts)
    out = BiExoPaper.sensJob(cfg, J(k).ctx, J(k), fullfile(outDir, J(k).jobId + ".mat"));
    send(q, sprintf('  %-26s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
T = BiExoPaper.collectJobs(outDir);
writetable(splitvars(T), fullfile(cfg.paths.results, 'analysis', 'stage10_results.csv'));
disp('STAGE10 DONE')
