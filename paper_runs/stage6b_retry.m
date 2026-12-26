% STAGE 6b: retry failed stage-6 controller jobs by continuation, and re-solve
% every no-mass Sim2 reference from Sim1 (keep the lower-cost local optimum).
% onset30 is skipped where the 30%-GC angle is not below the transition angle
% (dorsiflexion phase undefined).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs jobs
cfg = BiExoPaper.config();
idx = BiExoPaper.available(cfg);
O = load(fullfile(cfg.paths.results,'optima.mat'));
inDir = fullfile(cfg.paths.results,'jobs','stage6');
outDir = fullfile(cfg.paths.results,'jobs','stage6b'); if ~exist(outDir,'dir'), mkdir(outDir); end
T6 = BiExoPaper.collectJobs(inDir);
T2 = [BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2')); BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage5'))];
jobs = struct('jobId',{},'pIdx',{},'kind',{},'cond',{},'theta',{},'X0',{},'aOld',{},'aNew',{},'startDorsi',{});
for k = 1:numel(idx)
    P = cfg.participants(idx(k)); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, P.id, 'sim2_unpowered')); r2 = S2.result; clear S2
    [aOld, aNew] = BiExoPaper.onsetAngles(r2.problem, r2.X, 0.30);
    ctx.X2 = r2.X;
    S1 = load(fullfile(cfg.paths.results, P.id, 'sim1_no_exo')); X1 = S1.result.X; clear S1
    ctxs(k) = ctx; %#ok<SAGROW>
    jobs(end+1) = struct('jobId', id + "_sim2_noMass_fromSim1", 'pIdx', k, 'kind', 'sim2', 'cond', 'noMass', 'theta', nan(1,4), 'X0', X1, 'aOld', aOld, 'aNew', aNew, 'startDorsi', NaN); %#ok<SAGROW>
    igs = struct('default', ctx.X0, 'personal', ctx.X0);
    f = fullfile(cfg.paths.results, P.id, "res_" + id + "_default.mat"); if isfile(f), S = load(f); igs.default = S.result.X; end
    f = fullfile(cfg.paths.results, P.id, "res_cross_opt" + id + "_on_" + id + ".mat"); if isfile(f), S = load(f); igs.personal = S.result.X; end
    th = struct('default', cfg.theta.default, 'personal', O.thetaP(k,:));
    for ctrl = {'default','personal'}
        for cond = {'noMass','onset30'}
            jid = id + "_" + ctrl{1} + "_" + cond{1};
            r = T6(T6.jobId == jid, :);
            if isempty(r) || r.converged == 1, continue; end
            if strcmp(cond{1}, 'onset30') && aNew >= ctx.startAngle(2)
                fprintf('[%s] skip %s: 30%%GC angle %.2f >= transition %.2f deg\n', id, jid, aNew*180/pi, ctx.startAngle(2)*180/pi);
                continue
            end
            jobs(end+1) = struct('jobId', jid, 'pIdx', k, 'kind', 'ctrl', 'cond', cond{1}, 'theta', th.(ctrl{1}), ...
                'X0', igs.(ctrl{1}), 'aOld', aOld, 'aNew', aNew, 'startDorsi', NaN); %#ok<SAGROW>
        end
    end
end
todo = arrayfun(@(j) ~isfile(fullfile(outDir, j.jobId + ".mat")), jobs);
J = jobs(todo);
fprintf('[stage6b] %d jobs, %d to run (%s)\n', numel(jobs), numel(J), char(datetime('now')));
BiExoPaper.startPool(cfg);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
parfor k = 1:numel(J)
    out = BiExoPaper.sensRetry(cfg, ctxs(J(k).pIdx), J(k), fullfile(outDir, J(k).jobId + ".mat"));
    send(q, sprintf('  %-30s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
T = BiExoPaper.collectJobs(outDir);
writetable(splitvars(T), fullfile(cfg.paths.results, 'analysis', 'stage6b_results.csv'));
disp('STAGE6B DONE')
