function info = runBaselines(cfg, P)
%RUNBASELINES Standing, Sim1, Sim2 and Sim3 for one participant, with exo mass.
%
%   Sim1  no exoskeleton                    tracks noExo trial
%   Sim2  unpowered exo (+1.4 kg/leg)       tracks unpowered trial
%   Sim3  powered exo, default controller   tracks powered (default) trial
%   Controller onset/offset angles are taken from Sim2 (as in the thesis).
%   Results are cached in results_paper/<id>/.

outDir = fullfile(cfg.paths.results, P.id);
if ~exist(outDir,'dir'), mkdir(outDir); end
f.standing = fullfile(outDir,'sim0_standing');
f.sim1     = fullfile(outDir,'sim1_no_exo');
f.sim2     = fullfile(outDir,'sim2_unpowered');
f.sim3     = fullfile(outDir,'sim3_powered_default');
info = struct('id',P.id);

solver = IPOPT();
solver.setOptionField('max_iter', cfg.inner.maxIter);
solver.setOptionField('print_level', 0);
mf = cfg.modelFile;

% ---- Standing + Sim1 (no exo; unaffected by the mass bug, re-solved for provenance)
td1 = TrackingData.loadStruct(fullfile(cfg.paths.data, P.noExo));
bw1 = td1.participantMass; bh1 = td1.participantHeight;
if ~exist([f.standing '.mat'],'file')
    model = Gait2dc(mf, bh1, bw1);
    r = solver.solve(BIOROB2024.standing2D(model, f.standing));
    r.save(f.standing);
end
if ~exist([f.sim1 '.mat'],'file')
    model = Gait2dc(mf, bh1, bw1);
    tDur1 = td1.variables.mean{strcmp(td1.variables.name,'dur')};
    tSpd1 = td1.extractData('speed','speed').variables.mean{1};
    % Initial guess: the thesis Sim1 solution (Sim1 has no exo, so it is unaffected
    % by the mass bug). Starting from standing gave a poor local optimum for P2
    % (9.06 vs 3.49 W/kg); for all other participants both starts give the same solution.
    fTh = fullfile(cfg.paths.thesis, sprintf('Par%d', P.num), 'sim1_no_exo_walking.mat');
    if isfile(fTh)
        St = load(fTh); X0 = St.result.X; clear St
        model = Gait2dc(mf, bh1, bw1);   % re-init mex after loading
    else
        X0 = f.standing;
    end
    p1 = BiExoPaper.buildProblem(cfg, model, td1, tSpd1, tDur1, X0, f.sim1, 0);
    r = solver.solve(p1); assertConverged(r, 'Sim1', P.id); r.save(f.sim1);
end

% ---- Sim2: unpowered exo, WITH mass
td2 = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
bw = td2.participantMass; bh = td2.participantHeight;
tDur = td2.variables.mean{strcmp(td2.variables.name,'dur')};
tSpd = td2.extractData('speed','speed').variables.mean{1};
if ~exist([f.sim2 '.mat'],'file')
    S = load(f.sim1); X0 = S.result.X; clear S
    model = Gait2dc(mf, bh, bw);
    model.setExtraMass(cfg.inner.exoMassRows);
    p2 = BiExoPaper.buildProblem(cfg, model, td2, tSpd, tDur, X0, f.sim2, 0);
    model.setExtraMass(cfg.inner.exoMassRows); checkMass(cfg, bw, 'Sim2');
    r = solver.solve(p2); checkMass(cfg, bw, 'Sim2 post');
    assertConverged(r, 'Sim2', P.id); r.save(f.sim2);
end
S = load(f.sim2); r2 = S.result; clear S
[sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);

% ---- Sim3: powered default, WITH mass, tracks the measured default trial
if ~exist([f.sim3 '.mat'],'file')
    % Continuation strategies (each row = [torqueScale massScale]); the first
    % that converges through all steps is used. The final step is always the
    % full problem (torque scale 1, mass scale 1).
    St = load(fullfile(cfg.paths.thesis, sprintf('Par%d', P.num), 'sim3_powered_default_walking.mat'));
    Xthesis = St.result.X; clear St
    attempts = { ...
        {'direct',     r2.X,    [1 1]}, ...
        {'torqueCont', r2.X,    [0.25 1; 0.5 1; 0.75 1; 1 1]}, ...
        {'massCont',   Xthesis, [1 0; 1 0.25; 1 0.5; 1 0.75; 1 1]}, ...
        {'bothCont',   r2.X,    [0.1 1; 0.2 1; 0.35 1; 0.5 1; 0.65 1; 0.8 1; 0.9 1; 1 1]}};
    if isfield(P, 'sim3Start'), attempts = attempts(P.sim3Start:end); end
    r = [];
    for a = 1:numel(attempts)
        X0 = attempts{a}{2}; steps = attempts{a}{3};
        for s = 1:size(steps,1)
            rows = cfg.inner.exoMassRows; rows(:,2) = steps(s,2)*rows(:,2);
            td3 = TrackingData.loadStruct(fullfile(cfg.paths.data, P.powered));
            model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, steps(s,1)*cfg.inner.peakTorqueFrac*bw, ...
                cfg.theta.default(1:2), cfg.theta.default(3:4), mf, bh, bw);
            if isfield(cfg.inner,'torqueSatEps'), model.satEps = cfg.inner.torqueSatEps; end
            model.setExtraMass(rows);
            p3 = BiExoPaper.buildProblem(cfg, model, td3, tSpd, tDur, X0, f.sim3, 1);
            model.setExtraMass(rows);
            r = solver.solve(p3);
            okA = r.info.status == 0 || r.info.status == 1;
            fprintf('[%s] Sim3 %s step %d [torque %.2f mass %.2f]: status %d, %d iter\n', ...
                P.id, attempts{a}{1}, s, steps(s,1), steps(s,2), r.info.status, r.info.iter);
            if ~okA, break; end
            X0 = r.X;
        end
        if okA, break; end
    end
    checkMass(cfg, bw, 'Sim3 post');
    assertConverged(r, 'Sim3', P.id); r.save(f.sim3);
    info.sim3Attempt = attempts{a}{1};
end

% ---- Summary
for k = {'sim1','sim2','sim3'}
    S = load(f.(k{1})); info.(['cost_' k{1}]) = S.result.problem.getMetabolicCost(S.result.X);
end
info.startAngle = sa; info.endAngle = ea;
fprintf('[%s] baselines: Sim1 %.4f  Sim2 %.4f  Sim3 %.4f W/kg\n', P.id, info.cost_sim1, info.cost_sim2, info.cost_sim3);
end

function checkMass(cfg, bw, label)
m = gait2dc('Get','Total Mass'); e = bw + 2*sum(cfg.inner.exoMassRows(:,2));
assert(abs(m-e) < cfg.inner.massTol, 'BiExoPaper:mass', '%s: mass %.4f expected %.4f', label, m, e);
end

function assertConverged(r, label, id)
if ~(r.info.status == 0 || r.info.status == 1)
    error('BiExoPaper:baseline', '%s %s did not converge (IPOPT status %d).', id, label, r.info.status);
end
end
