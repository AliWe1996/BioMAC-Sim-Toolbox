% STAGE 6: sensitivity of predicted savings to (a) the exo mass and (b) the
% dorsiflexion onset (coded ~15% GC vs documented 30% GC).
% Controllers: default and personal optimum (optima.mat) for every participant.
%   noMass : exo mass removed, controller geometry unchanged; reference =
%            Sim2 re-solved without mass (sens_sim2_noMass)
%   onset30: mass kept, dorsiflexion start angle at 30% GC; reference = Sim2
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs jobs
cfg = BiExoPaper.config();
idx = BiExoPaper.available(cfg);
O = load(fullfile(cfg.paths.results,'optima.mat'));
outDir = fullfile(cfg.paths.results,'jobs','stage6'); if ~exist(outDir,'dir'), mkdir(outDir); end
jobs = struct('jobId',{},'pIdx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{});
geo = table();
for k = 1:numel(idx)
    P = cfg.participants(idx(k)); id = P.id;
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, id, 'sim2_unpowered')); r2 = S2.result; clear S2
    [aOld, aNew, nq] = BiExoPaper.onsetAngles(r2.problem, r2.X, 0.30);
    fprintf('[%s] nq=%d  coded start %.2f deg (ctx %.2f)  30%%GC start %.2f deg  transition %.2f deg  end %.2f deg\n', ...
        id, nq, aOld*180/pi, ctx.startAngle(1)*180/pi, aNew*180/pi, ctx.startAngle(2)*180/pi, ctx.endAngle(2)*180/pi);
    geo = [geo; table(string(id), aOld*180/pi, aNew*180/pi, ctx.startAngle(2)*180/pi, ctx.endAngle(2)*180/pi, ...
        'VariableNames', {'participant','startCoded_deg','start30_deg','transition_deg','end_deg'})]; %#ok<AGROW>
    ctx.X2 = r2.X;
    igD = ctx.X0; f = fullfile(cfg.paths.results, id, "res_" + id + "_default.mat");
    if isfile(f), S = load(f); igD = S.result.X; clear S, end
    igO = ctx.X0; f = fullfile(cfg.paths.results, id, "res_cross_opt" + id + "_on_" + id + ".mat");
    if isfile(f), S = load(f); igO = S.result.X; clear S, end
    ctxs(k) = ctx; %#ok<SAGROW>
    jobs(end+1) = struct('jobId', id + "_sim2_noMass", 'pIdx', k, 'kind', 'sim2', 'cond', 'noMass', 'theta', nan(1,4), 'X0', r2.X, 'startDorsi', NaN); %#ok<SAGROW>
    for cond = {'noMass','onset30'}
        jobs(end+1) = struct('jobId', id + "_default_" + cond{1}, 'pIdx', k, 'kind', 'ctrl', 'cond', cond{1}, 'theta', cfg.theta.default, 'X0', igD, 'startDorsi', aNew); %#ok<SAGROW>
        jobs(end+1) = struct('jobId', id + "_personal_" + cond{1}, 'pIdx', k, 'kind', 'ctrl', 'cond', cond{1}, 'theta', O.thetaP(k,:), 'X0', igO, 'startDorsi', aNew); %#ok<SAGROW>
    end
end
writetable(geo, fullfile(cfg.paths.results, 'analysis', 'stage6_geometry.csv'));
todo = arrayfun(@(j) ~isfile(fullfile(outDir, j.jobId + ".mat")), jobs);
J = jobs(todo);
fprintf('[stage6] %d jobs, %d to run (%s)\n', numel(jobs), numel(J), char(datetime('now')));
BiExoPaper.startPool(cfg);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
parfor k = 1:numel(J)
    out = BiExoPaper.sensJob(cfg, ctxs(J(k).pIdx), J(k), fullfile(outDir, J(k).jobId + ".mat"));
    send(q, sprintf('  %-28s cost %.4f %-14s %4.0fs %s (%s)', J(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
T = BiExoPaper.collectJobs(outDir);
writetable(splitvars(T), fullfile(cfg.paths.results, 'analysis', 'stage6_results.csv'));
disp('STAGE6 DONE')

