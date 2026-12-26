function ctx = loadContext(cfg, P)
%LOADCONTEXT Everything a controller evaluation needs for one participant.
%   The initial guess is the corrected Sim3 solution (as in the thesis, where
%   every inner solve started from the powered-default solution), returned as
%   a numeric vector so that no file is loaded during problem construction.
%   If Sim3 did not converge for a participant (P1, P2 after the mass fix),
%   the predicted default solution (default controller, unpowered tracking,
%   reached by torque continuation from Sim2) is used as initial guess.
outDir = fullfile(cfg.paths.results, P.id);
S2 = load(fullfile(outDir,'sim2_unpowered')); r2 = S2.result;
td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
ctx = struct();
ctx.id = P.id; ctx.num = P.num;
ctx.bodyMass = td.participantMass; ctx.bodyHeight = td.participantHeight;
ctx.targetDuration = td.variables.mean{strcmp(td.variables.name,'dur')};
ctx.targetSpeed    = td.extractData('speed','speed').variables.mean{1};
[ctx.startAngle, ctx.endAngle] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
ctx.maxDF = ctx.startAngle(2) + 5*pi/180;   % findStartEndAngles: peak-torque angle = maxDF - 5 deg
ctx.costSim2 = real(r2.problem.getMetabolicCost(r2.X));
if isfield(cfg.inner,'igFile') && isfile(fullfile(outDir, [cfg.inner.igFile '.mat']))
    % v3: default controller at the variant's peak torque (built in stage1_v3)
    S3 = load(fullfile(outDir, cfg.inner.igFile)); r3 = S3.result;
    ctx.igSource = string(cfg.inner.igFile);
    ctx.costSim3 = NaN;
    if isfile(fullfile(outDir,'sim3_powered_default.mat'))
        S = load(fullfile(outDir,'sim3_powered_default')); ctx.costSim3 = real(S.result.problem.getMetabolicCost(S.result.X)); clear S
    end
elseif isfile(fullfile(outDir,'sim3_powered_default.mat'))
    S3 = load(fullfile(outDir,'sim3_powered_default')); r3 = S3.result;
    ctx.igSource = "sim3";
    ctx.costSim3 = real(r3.problem.getMetabolicCost(r3.X));
elseif isfile(fullfile(outDir,'ig_default_unpowered.mat'))
    S3 = load(fullfile(outDir,'ig_default_unpowered')); r3 = S3.result;
    ctx.igSource = "predictedDefault";
    ctx.costSim3 = NaN;
elseif isfile(fullfile(outDir,'ig_inner.mat'))
    % P1 (v1): predicted solution of the thesis-deployed controller
    S3 = load(fullfile(outDir,'ig_inner')); r3 = S3.result;
    ctx.igSource = "predictedDeployed";
    ctx.costSim3 = NaN;
else
    % v2 fallback: the unpowered simulation itself (BioRob 2024 chain)
    r3 = r2;
    ctx.igSource = "sim2";
    ctx.costSim3 = NaN;
end
ctx.X0 = r3.X;
ctx.musSD = BiExoPaper.musSet(cfg, P);   % [] unless v3mus (participant-specific muscle set)
ctx.files = struct('unpowered', P.unpowered, 'powered', P.powered, 'optimised', P.optimised, 'noExo', P.noExo);
end
