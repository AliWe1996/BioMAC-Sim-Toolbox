% STAGE 9: BioRob 2024 cohort through the pipeline + tracking normalisation test.
%  BioRob data (Queen's, 7 participants, T1 = unpowered baseline) converted with
%  BiExoPaper.biorobToTracking (validated against the BioRob P2 tracking file).
%  C1 'bioRob' : no exo mass, Wreg 1e-4, var column = SD (as BioRob 2024)
%  C2 'pipeSD' : exo mass, Wreg 0.01, var column = SD
%  C3 'pipeVar': exo mass, Wreg 0.01, var column = SD^2 (true variance, as thesis files)
%  C4 'thesisSD': thesis cohort, current settings, var column = sqrt(thesis var) (= SD)
%  Chain as BioRob: standing -> Sim2 (unpowered) -> default controller (IG = Sim2);
%  fallback for controllers: torque continuation from Sim2. Geometry from each Sim2.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear jobs ctxB C
cfg0 = BiExoPaper.config(); cfg0.inner.maxIter = 5000;   % Sim2 from standing uses 10000 (cB1 below)
bioIds = {'B1','B2','B4','B5','B6','B7','B8'};
resB = fullfile(cfg0.paths.results, 'biorob_cohort'); for i = 1:numel(bioIds), d = fullfile(resB, bioIds{i}); if ~exist(d,'dir'), mkdir(d); end, end
outDir = fullfile(cfg0.paths.results, 'jobs', 'stage9'); if ~exist(outDir,'dir'), mkdir(outDir); end
C = struct();
C.bioRob  = struct('mass', zeros(0,4), 'Wreg', 1e-4, 'vm', 'sd');
C.pipeSD  = struct('mass', cfg0.inner.exoMassRows, 'Wreg', 0.01, 'vm', 'sd');
C.pipeVar = struct('mass', cfg0.inner.exoMassRows, 'Wreg', 0.01, 'vm', 'var');
mkcfg = @(c) makeCfg(cfg0, c, fullfile(R,'data','BIOROB24'), resB);
pool = BiExoPaper.startPool(cfg0);
opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
q = parallel.pool.DataQueue; afterEach(q, @(s) fprintf('%s\n', s));
done = @(jid) isfile(fullfile(outDir, jid + ".mat"));
% ---- contexts for the BioRob cohort (per variance mode)
ctxB = struct();
for i = 1:numel(bioIds)
    id = bioIds{i};
    for vm = {'sd','var'}
        f = sprintf('%s_T1_%s.mat', id, vm{1});
        td = TrackingData.loadStruct(fullfile(R,'data','BIOROB24',f));
        c = struct('id', id, 'num', i, 'bodyMass', td.participantMass, 'bodyHeight', td.participantHeight, ...
            'targetDuration', td.variables.mean{strcmp(td.variables.name,'dur')}, ...
            'targetSpeed', td.extractData('speed','speed').variables.mean{1}, ...
            'startAngle', [NaN NaN], 'endAngle', [NaN NaN], 'X0', [], 'X2', [], 'files', struct('unpowered', f));
        ctxB.(id).(vm{1}) = c;
    end
end
% ---- P0: standing
stand = @(id) fullfile(resB, id, 'standing');
J0 = bioIds(~cellfun(@(id) isfile(stand(id) + ".mat"), bioIds));
fprintf('[stage9 P0] standing: %d to run (%s)\n', numel(J0), char(datetime('now')));
parfor (k = 1:numel(J0), opts)
    c = ctxB.(J0{k}).sd; o = BiExoPaper.biorobStanding(cfg0, c, stand(J0{k}));
    send(q, sprintf('  %-26s %-14s %4.0fs', J0{k} + "_standing", o.failMode, o.seconds));
end
% ---- P1: C1 Sim2 (from standing) + thesis C4 jobs
jobs = struct('jobId',{},'cfg',{},'ctx',{},'kind',{},'cond',{},'theta',{},'X0',{},'startDorsi',{},'noRetry',{});
cB1 = mkcfg(C.bioRob); cB1s = cB1; cB1s.inner.maxIter = 10000;
for i = 1:numel(bioIds)
    id = bioIds{i}; jid = string(id) + "_sim2_bioRob";
    if ~isfile(stand(id) + ".mat")
        % standing did not converge (B7): start Sim2 from B2's converged C1 Sim2 instead
        fB2 = fullfile(resB, 'B2', "sens_B2_sim2_bioRob.mat"); jid = jid + "_igB2";
        if isfile(fB2) && ~done(jid)
            S = load(fB2); jobs(end+1) = struct('jobId', jid, 'cfg', cB1s, 'ctx', ctxB.(id).sd, 'kind', 'sim2', 'cond', 'bioRob', 'theta', nan(1,4), 'X0', S.result.X, 'startDorsi', NaN, 'noRetry', false); clear S %#ok<SAGROW>
        end
        continue
    end
    if done(jid)   % an earlier attempt failed (B7, standing missing at the time): retry under a new id
        S = load(fullfile(outDir, jid + ".mat")); if ~S.out.converged, jid = jid + "_retry"; end; clear S
    end
    if ~done(jid), jobs(end+1) = struct('jobId', jid, 'cfg', cB1s, 'ctx', ctxB.(id).sd, 'kind', 'sim2', 'cond', 'bioRob', 'theta', nan(1,4), 'X0', char(stand(id)), 'startDorsi', NaN, 'noRetry', false); end %#ok<SAGROW>
end
cfgT = cfg0; cfgT.paths.data = fullfile(R,'data','ExoBilevel_sd');
O = load(fullfile(cfg0.paths.results,'optima.mat')); idx = BiExoPaper.available(cfg0);
for k = 1:numel(idx)
    P = cfg0.participants(idx(k)); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfgT, P);
    S2 = load(fullfile(cfg0.paths.results, P.id, 'sim2_unpowered')); ctx.X2 = S2.result.X; clear S2
    igD = ctx.X0; f = fullfile(cfg0.paths.results, P.id, "res_" + id + "_default.mat"); if isfile(f), S = load(f); igD = S.result.X; end
    igO = ctx.X0; f = fullfile(cfg0.paths.results, P.id, "res_cross_opt" + id + "_on_" + id + ".mat"); if isfile(f), S = load(f); igO = S.result.X; end
    cand = {id + "_sim2_thesisSD", 'sim2', nan(1,4), ctx.X2; id + "_default_thesisSD", 'ctrl', cfg0.theta.default, igD; id + "_personal_thesisSD", 'ctrl', O.thetaP(k,:), igO};
    for j = 1:3
        if id == "P1" && j == 2, continue; end
        if ~done(cand{j,1}), jobs(end+1) = struct('jobId', cand{j,1}, 'cfg', cfgT, 'ctx', ctx, 'kind', cand{j,2}, 'cond', 'thesisSD', 'theta', cand{j,3}, 'X0', cand{j,4}, 'startDorsi', NaN, 'noRetry', true); end %#ok<SAGROW>
    end
end
runPhase(jobs, outDir, opts, q, 'P1');
% ---- P2: C2/C3 Sim2 (from C1 Sim2) and C1 default (from C1 Sim2)
jobs = jobs([]);
for i = 1:numel(bioIds)
    id = bioIds{i}; f1 = fullfile(resB, id, "sens_" + id + "_sim2_bioRob.mat");
    if ~isfile(f1), f1 = fullfile(resB, id, "sens_" + id + "_sim2_bioRob_retry.mat"); end
    if ~isfile(f1), f1 = fullfile(resB, id, "sens_" + id + "_sim2_bioRob_igB2.mat"); end
    if ~isfile(f1), fprintf('[%s] C1 Sim2 missing\n', id); continue; end
    S = load(f1); X1 = S.result.X; [sa, ea] = BIOROB2024.findStartEndAngles(S.result.problem, X1); clear S
    for cn = {'pipeSD','pipeVar'}
        jid = string(id) + "_sim2_" + cn{1}; c = ctxB.(id).(C.(cn{1}).vm);
        if ~done(jid), jobs(end+1) = struct('jobId', jid, 'cfg', mkcfg(C.(cn{1})), 'ctx', c, 'kind', 'sim2', 'cond', cn{1}, 'theta', nan(1,4), 'X0', X1, 'startDorsi', NaN, 'noRetry', false); end %#ok<SAGROW>
    end
    c = ctxB.(id).sd; c.startAngle = sa; c.endAngle = ea; c.X0 = X1; c.X2 = X1;
    jid = string(id) + "_default_bioRob";
    if ~done(jid), jobs(end+1) = struct('jobId', jid, 'cfg', cB1, 'ctx', c, 'kind', 'ctrl', 'cond', 'bioRob', 'theta', cfg0.theta.default, 'X0', X1, 'startDorsi', NaN, 'noRetry', false); end %#ok<SAGROW>
end
runPhase(jobs, outDir, opts, q, 'P2');
% ---- P3: C2/C3 default (from own Sim2, own geometry)
jobs = jobs([]);
for i = 1:numel(bioIds)
    id = bioIds{i};
    for cn = {'pipeSD','pipeVar'}
        f2 = fullfile(resB, id, "sens_" + id + "_sim2_" + cn{1} + ".mat");
        if ~isfile(f2), fprintf('[%s] %s Sim2 missing\n', id, cn{1}); continue; end
        S = load(f2); X2 = S.result.X; [sa, ea] = BIOROB2024.findStartEndAngles(S.result.problem, X2); clear S
        c = ctxB.(id).(C.(cn{1}).vm); c.startAngle = sa; c.endAngle = ea; c.X0 = X2; c.X2 = X2;
        jid = string(id) + "_default_" + cn{1};
        if ~done(jid), jobs(end+1) = struct('jobId', jid, 'cfg', mkcfg(C.(cn{1})), 'ctx', c, 'kind', 'ctrl', 'cond', cn{1}, 'theta', cfg0.theta.default, 'X0', X2, 'startDorsi', NaN, 'noRetry', false); end %#ok<SAGROW>
    end
end
runPhase(jobs, outDir, opts, q, 'P3');
T = BiExoPaper.collectJobs(outDir);
writetable(splitvars(T), fullfile(cfg0.paths.results, 'analysis', 'stage9_results.csv'));
disp('STAGE9 DONE')

function runPhase(jobs, outDir, opts, q, tag)
fprintf('[stage9 %s] %d jobs (%s)\n', tag, numel(jobs), char(datetime('now')));
parfor (k = 1:numel(jobs), opts)
    out = BiExoPaper.sensJob(jobs(k).cfg, jobs(k).ctx, jobs(k), fullfile(outDir, jobs(k).jobId + ".mat"));
    send(q, sprintf('  %-26s cost %.4f %-14s %4.0fs %s (%s)', jobs(k).jobId, out.metCost, out.failMode, out.seconds, out.message, char(datetime('now','Format','HH:mm:ss'))));
end
end

function cf = makeCfg(cfg0, c, dataDir, resDir)
cf = cfg0;
cf.inner.exoMassRows = c.mass;
cf.inner.Wreg = c.Wreg;
cf.paths.data = dataDir;
cf.paths.results = resDir;
end
