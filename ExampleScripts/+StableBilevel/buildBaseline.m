function ctx = buildBaseline(cfg, participant)
%BUILDBASELINE  Solve (or load) the Sim 1 -> Sim 2 -> Sim 3 chain.
%
%   ctx = StableBilevel.buildBaseline(cfg, participant)
%
%   Returns a context struct holding everything the inner solve needs:
%   the Sim 2 result (which defines the torque onset/offset angles), the
%   Sim 3 file used as the initial guess, participant anthropometrics and
%   the target speed and stride duration.
%
%   Results are cached under cfg.paths.results/<id>/, so this is expensive
%   only the first time per participant.

id      = participant.id;
outDir  = fullfile(cfg.paths.results, id);
if ~exist(outDir, 'dir'), mkdir(outDir); end

f_standing = fullfile(outDir, 'sim_standing');
f_sim1     = fullfile(outDir, 'sim1_no_exo_walking');
f_sim2     = fullfile(outDir, 'sim2_unpowered_walking');
f_sim3     = fullfile(outDir, 'sim3_powered_default_walking');

solver = IPOPT();
solver.setOptionField('max_iter', cfg.inner.maxIter);
if ~isempty(cfg.inner.ipoptTol)
    solver.setOptionField('tol', cfg.inner.ipoptTol);   % CHANGE 6
end

mf = cfg.paths.modelFile;

%% ── Stage 0: standing ───────────────────────────────────────────────────────
td1 = TrackingData.loadStruct(fullfile(cfg.paths.data, participant.noExo));
bw1 = td1.participantMass;  bh1 = td1.participantHeight;

if ~exist([f_standing '.mat'], 'file')
    fprintf('  [%s] solving standing...\n', id);
    clear model
    model = Gait2dc(mf, bh1, bw1);
    r = solver.solve(BIOROB2024.standing2D(model, f_standing));
    r.save(f_standing);
end

%% ── Sim 1: no exoskeleton ───────────────────────────────────────────────────
if ~exist([f_sim1 '.mat'], 'file')
    fprintf('  [%s] solving Sim 1 (no exo)...\n', id);
    clear model
    model = Gait2dc(mf, bh1, bw1);
    tDur1 = td1.variables.mean{strcmp(td1.variables.name, 'dur')};
    tSpd1 = td1.extractData('speed', 'speed').variables.mean{1};
    p1 = BIOROB2024.walking2D_fixedsteprate(model, cfg.inner.Wtrack, f_sim1, ...
            td1, tSpd1, tDur1, cfg.inner.isSymmetric, f_standing, 0);
    r = solver.solve(p1);  r.save(f_sim1);
end

%% ── Sim 2: unpowered exoskeleton ────────────────────────────────────────────
td2 = TrackingData.loadStruct(fullfile(cfg.paths.data, participant.unpowered));
bw = td2.participantMass;  bh = td2.participantHeight;
tDur = td2.variables.mean{strcmp(td2.variables.name, 'dur')};
tSpd = td2.extractData('speed', 'speed').variables.mean{1};

if ~exist([f_sim2 '.mat'], 'file')
    fprintf('  [%s] solving Sim 2 (unpowered)...\n', id);
    clear model
    model = Gait2dc(mf, bh, bw);
    applyExoMass(cfg);
    p2 = BIOROB2024.walking2D_fixedsteprate(model, cfg.inner.Wtrack, f_sim2, ...
            td2, tSpd, tDur, cfg.inner.isSymmetric, f_sim1, 0);
    r = solver.solve(p2);  r.save(f_sim2);
end
S2 = load(f_sim2);  resultSim2 = S2.result;

% Torque onset/offset angles are defined by the unpowered solution and are
% therefore FIXED for the whole campaign. Computed once here so that every
% evaluation sees an identical controller geometry.
[startAngle, endAngle] = BIOROB2024.findStartEndAngles(resultSim2.problem, ...
                                                       resultSim2.X);

%% ── Sim 3: powered, default controller (the inner-loop initial guess) ───────
if ~exist([f_sim3 '.mat'], 'file')
    fprintf('  [%s] solving Sim 3 (powered, default)...\n', id);
    td3 = TrackingData.loadStruct(fullfile(cfg.paths.data, participant.powered));
    clear model
    model = Gait2dc_HumoAnkle(startAngle, endAngle, cfg.inner.minTorque, ...
                cfg.inner.peakTorqueFrac*bw, [0.0 0.0], [0.4 0.0], mf, bh, bw);
    applyExoMass(cfg);
    p3 = BIOROB2024.walking2D_fixedsteprate(model, cfg.inner.Wtrack, f_sim3, ...
            td3, tSpd, tDur, cfg.inner.isSymmetric, f_sim2, 1);
    r = solver.solve(p3);  r.save(f_sim3);
end

%% ── Assemble context ────────────────────────────────────────────────────────
ctx = struct();
ctx.id              = id;
ctx.outDir          = outDir;
ctx.resultSim2      = resultSim2;
ctx.initialGuessFile = f_sim3;
ctx.startAngle      = startAngle;
ctx.endAngle        = endAngle;
ctx.bodyMass        = bw;
ctx.bodyHeight      = bh;
ctx.targetSpeed     = tSpd;
ctx.targetDuration  = tDur;
ctx.trackingPath    = fullfile(cfg.paths.data, participant.unpowered);

% Provenance: hash the two inputs that the reproducibility investigation
% could not rule out, plus the code state.
if cfg.provenance.record
    ctx.provenance = StableBilevel.provenance(cfg, ctx);
end

% Reference costs for reporting reductions.
ctx.costSim2 = resultSim2.problem.getMetabolicCost(resultSim2.X);
S3 = load(f_sim3);
ctx.costSim3 = S3.result.problem.getMetabolicCost(S3.result.X);

fprintf(['  [%s] baseline ready | mass %.2f kg | speed %.3f m/s | ' ...
         'dur %.3f s | Sim2 %.4f | Sim3 %.4f W/kg\n'], ...
        id, bw, tSpd, tDur, ctx.costSim2, ctx.costSim3);
end


% ==========================================================================
function applyExoMass(cfg)
gait2dc('Set', 'Extra Mass', [2, cfg.inner.exoMassShank, 0, 0]);
gait2dc('Set', 'Extra Mass', [3, cfg.inner.exoMassFoot,  0, 0]);
end
