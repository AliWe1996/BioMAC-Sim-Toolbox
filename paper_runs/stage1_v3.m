% STAGE 1 (v3): baselines + initial guess for the 1 Nm/kg timing run.
%   (a) Sim0-Sim3 are copied from results_paper_v2: the inner loop is identical and the
%       unpowered conditions (Sim1, Sim2) do not depend on the peak torque. Sim3 (0.75 Nm/kg,
%       tracking the measured default trial) is kept as reference and as fallback guess.
%   (b) Initial guess for all v3 solves: default controller at 1 Nm/kg tracking the
%       unpowered trial, by torque continuation 0.75 -> 0.875 -> 1.0 Nm/kg from Sim3
%       (fallback: 0.25 -> 1.0 from Sim2). Saved as <P>/ig_default_1Nmkg.mat.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant, 'v3'));
P = cfg.participants;
for i = 1:numel(P)
    src = fullfile(cfg.paths.baselinesFrom, P(i).id); dst = fullfile(cfg.paths.results, P(i).id);
    if ~exist(dst,'dir'), mkdir(dst); end
    for f = {'sim0_standing','sim1_no_exo','sim2_unpowered','sim3_powered_default'}
        for ext = {'.mat','.log','_ipopt.log'}
            s = fullfile(src, [f{1} ext{1}]);
            d = fullfile(dst, [f{1} ext{1}]);
            if cfg.inner.musSDLevel > 0 && strcmp(f{1}, 'sim2_unpowered')
                d = fullfile(dst, ['sim2_nominal' ext{1}]);   % v3mus: Sim2 is re-solved below
            end
            if isfile(s) && ~isfile(d), copyfile(s, d); end
        end
    end
end

% v3mus: unpowered reference (Sim2) re-solved with the participant's randomised muscles,
% starting from the nominal Sim2 (same tracking data, mass, weights as all other solves).
if cfg.inner.musSDLevel > 0
    BiExoPaper.startPool(cfg);
    msg = cell(numel(P),1);
    parfor k = 1:numel(P)
        dst = fullfile(cfg.paths.results, P(k).id);
        if isfile(fullfile(dst, 'sim2_unpowered.mat')), msg{k} = 'exists'; continue; end
        S = load(fullfile(dst, 'sim2_nominal')); X2 = S.result.X;
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, P(k).unpowered));
        dur = td.variables.mean{strcmp(td.variables.name,'dur')};
        spd = td.extractData('speed','speed').variables.mean{1};
        model = Gait2dc(cfg.modelFile, td.participantHeight, td.participantMass);
        BiExoPaper.randomiseMuscles(model, BiExoPaper.musSet(cfg, P(k)));
        model.setExtraMass(cfg.inner.exoMassRows);
        if ~exist(cfg.paths.tmp,'dir'), mkdir(cfg.paths.tmp); end
        pr = BiExoPaper.buildProblem(cfg, model, td, spd, dur, X2, fullfile(dst, 'sim2_unpowered'), 0);
        model.setExtraMass(cfg.inner.exoMassRows);
        assert(abs(gait2dc('Get','Total Mass') - (td.participantMass + 2*sum(cfg.inner.exoMassRows(:,2)))) < cfg.inner.massTol);
        sol = IPOPT(); sol.setOptionField('max_iter', 2*cfg.inner.maxIter); sol.setOptionField('print_level', 0);
        r = sol.solve(pr);
        if any(r.info.status == [0 1])
            r.save(fullfile(dst, 'sim2_unpowered'));
            msg{k} = sprintf('Sim2 randomised: %.4f (nominal %.4f)', real(pr.getMetabolicCost(r.X)), real(S.result.problem.getMetabolicCost(X2)));
        else
            msg{k} = sprintf('Sim2 randomised FAILED (status %d)', r.info.status);
        end
    end
    for k = 1:numel(P), fprintf('%s: %s\n', P(k).id, msg{k}); end
end
av = BiExoPaper.available(cfg);
fprintf('Stage 1 v3: baselines for %s\n', strjoin({P(av).id}, ', '));
for k = av, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
for k = setdiff(1:numel(P), av), ctxs(k) = ctxs(av(1)); end

BiExoPaper.startPool(cfg);
info = cell(numel(P),1);
parfor k = 1:numel(P)
    if ~ismember(k, av), continue; end
    ctx = ctxs(k);
    igf = fullfile(cfg.paths.results, P(k).id, cfg.inner.igFile);
    if isfile([igf '.mat']), info{k} = 'exists'; continue; end
    th = BiExoPaper.defaultTheta(cfg, ctx);
    S2 = load(fullfile(cfg.paths.results, P(k).id, 'sim2_unpowered')); X2 = S2.result.X;
    if isfield(cfg.inner,'igSteps'), st1 = cfg.inner.igSteps; else, st1 = [0.75 0.875 1.0]; end
    plans = {ctx.X0, st1; X2, [0.25 0.5 0.75 1.0]*cfg.inner.peakTorqueFrac};
    if ~isfield(cfg.inner,'igSteps'), plans{2,2} = [0.25 0.5 0.75 0.875 1.0]; end
    if isfield(cfg.theta,'ctrl') && strcmp(cfg.theta.ctrl,'time')   % time-based: Sim3 (angle-based gait) led to a poor local optimum
        plans = {X2, cfg.inner.peakTorqueFrac; X2, [0.25 0.5 0.75 1.0]*cfg.inner.peakTorqueFrac};
    end
    msg = 'failed';
    for a = 1:size(plans,1)
        c = ctx; c.X0 = plans{a,1}; okA = false;
        for sc = plans{a,2}
            cf = cfg; cf.inner.peakTorqueFrac = sc;
            sf = ''; if sc == plans{a,2}(end), sf = igf; end   % save only the full-torque solution
            [o, Xs] = BiExoPaper.solveController(cf, c, th, 'unpowered', sprintf('ig%03d', round(1000*sc)), sf);
            okA = o.converged == 1;
            fprintf('[%s] IG plan %d, %.3f Nm/kg: %s %.4f\n', P(k).id, a, sc, o.failMode, o.metCost);
            if ~okA, break; end
            c.X0 = Xs;
        end
        if okA, msg = sprintf('plan %d, cost %.4f', a, o.metCost); break; end
    end
    info{k} = msg;
end
for k = av, fprintf('%s: %s\n', P(k).id, info{k}); end
save(fullfile(cfg.paths.results, 'stage1_v3.mat'), 'info');
disp('STAGE1 v3 DONE')
