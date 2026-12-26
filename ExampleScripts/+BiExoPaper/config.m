function cfg = config()
%CONFIG Central configuration for the BiExo paper pipeline.
%
%   cfg = BiExoPaper.config()
%
%   Differences to the thesis pipeline (ExampleScripts/+BIOROB2024):
%   FIX 1  Exoskeleton mass. The thesis set the exo mass with
%          gait2dc('Set','Extra Mass',...) BEFORE building the problem.
%          Building the problem loads the initial-guess result file, which
%          re-initialises the gait2dc mex and silently drops the extra mass.
%          All 35 stored thesis solutions (Sim1-4b, P1-P7) satisfy the
%          dynamics only without exo mass. Here the mass is stored in the
%          model (Gait2dc.setExtraMass) and re-applied at every mex init,
%          and it is asserted immediately before and after every solve.
%   FIX 2  The initial guess is passed as a numeric X, so no result file is
%          loaded while the problem is built.
%   FIX 3  Solver status is read from IPOPT's info.status instead of parsing
%          a diary capture (works on parallel workers).
%   Everything else (model, objective weights, nodes, discretisation,
%   tracking signals, speed/duration constraints, controller geometry,
%   initial guess = powered-default solution) follows the thesis.

here = fileparts(mfilename('fullpath'));
cfg.paths.repo    = fileparts(fileparts(here));
cfg.paths.data    = fullfile(cfg.paths.repo, 'data', 'ExoBilevel');
cfg.paths.thesis  = fullfile(cfg.paths.repo, 'results_final');
cfg.paths.results = fullfile(cfg.paths.repo, 'results_paper');
cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
cfg.modelFile     = 'gait2dc_par.xls';

%% Inner loop (thesis settings unless stated)
cfg.inner.nNodes        = 50;
cfg.inner.euler         = 'BE';
cfg.inner.Wtrack        = 1;
cfg.inner.Weffort       = 100;
cfg.inner.effortExp     = 3;
cfg.inner.Wreg          = 0.01;
cfg.inner.isSymmetric   = 1;
cfg.inner.maxIter       = 3000;
cfg.inner.exoMassRows   = [2 0.7 0 0; 3 0.7 0 0];   % 0.7 kg shank + 0.7 kg foot per leg
cfg.inner.minTorque     = 0.5;      % Nm
cfg.inner.peakTorqueFrac= 0.75;     % Nm/kg
cfg.inner.maxPlausibleCost = 6.0;   % W/kg, above = degenerate
cfg.inner.massTol       = 1e-6;

%% Controller parameters [skewDorsi skewPlantar concDorsi concPlantar]
cfg.theta.names   = {'skewDorsi','skewPlantar','concDorsi','concPlantar'};
cfg.theta.default = [0 0 0.4 0];
cfg.theta.lb      = [-1 -1 -1 -1];
cfg.theta.ub      = [ 1  1  1  0.99];   % thesis: concPlantar = +1 crashed the inner loop
cfg.theta.param   = 'shape';            % 'shape' (skews + concavities) or 'timing' (v3)

%% Design / BO
cfg.design.nSobol     = 128;
cfg.design.sobolSeed  = 20261027;
cfg.bo.extraEvalsPersonal = 40;
cfg.bo.extraEvalsGroup    = 30;
cfg.bo.seed               = 1;
cfg.nWorkers              = 7;
if ~isempty(getenv('BIEXO_NWORKERS')), cfg.nWorkers = str2double(getenv('BIEXO_NWORKERS')); end   % override (2026-11-19: >5 workers failed to start)

cfg.inner.torqueSatEps  = 0;        % Nm, 0 = no torque saturation (thesis model)

%% Variant v2 (agreed 2026-10-29): BioRob-2024-style inner loop with exo mass
%   tracking normalised by the SD (data/ExoBilevel_sd, as the BioRob tracking files),
%   Wreg = 1e-4 (BioRob), exo torque smoothly saturated to [minTorque, peakTorque]
%   (stops the optimiser exploiting the linear extrapolation), results in results_paper_v2.
%   Selected with setenv('BIEXO_VARIANT','v2') before calling config().
cfg.variant = getenv('BIEXO_VARIANT'); if isempty(cfg.variant), cfg.variant = 'v1'; end
if strcmp(cfg.variant, 'v2') || startsWith(cfg.variant, 'v3')
    cfg.inner.Wreg         = 1e-4;
    cfg.inner.torqueSatEps = 0.5;
    cfg.paths.data    = fullfile(cfg.paths.repo, 'data', 'ExoBilevel_sd');
    cfg.paths.results = fullfile(cfg.paths.repo, 'results_paper_v2');
    cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
end

%% Variant v3 (agreed 2026-10-30): timing optimisation at 1 Nm/kg
%   Inner loop exactly as v2 (SD tracking, Wreg 1e-4, exo mass, torque saturation),
%   but peak torque 1.0 Nm/kg (Zhang et al. 2017) and a controller space that
%   contains timing instead of the (non-identifiable) skews:
%     theta = [concDorsi concPlantar onsetGap peakShift]
%     peak-torque angle = maxDF(Sim2) + peakShift            [deg], peakShift in [-10, 0]
%     onset angle       = peak-torque angle - onsetGap       [deg], onsetGap  in [2, 20]
%     (onsetGap >= 2 deg enforces onset < peak, i.e. no inverted geometry as in P3/P4)
%     skews fixed at 0, offset (toe-off angle) unchanged.
%   The default controller (thesis rule: onset = angle at 15% GC, peak = maxDF - 5 deg)
%   is theta = [0.4 0 gap_i -5] with the participant-specific gap from BiExoPaper.defaultTheta;
%   for P3/P4 that gap is negative (outside the search space) and the default is still
%   evaluated as such. Sim0-Sim3 are copied from v2 (unpowered conditions are unchanged).
if startsWith(cfg.variant, 'v3')
    cfg.inner.peakTorqueFrac = 1.0;
    cfg.inner.igFile  = 'ig_default_1Nmkg';     % default controller at 1 Nm/kg, built in stage1_v3
    cfg.paths.results = fullfile(cfg.paths.repo, 'results_paper_v3');
    cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
    cfg.paths.baselinesFrom = fullfile(cfg.paths.repo, 'results_paper_v2');
    cfg.theta.param   = 'timing';
    cfg.theta.names   = {'concDorsi','concPlantar','onsetGap','peakShift'};
    cfg.theta.default = [0.4 0 NaN -5];       % NaN: participant-specific, see defaultTheta
    cfg.theta.lb      = [-1 -1     2 -10];
    cfg.theta.ub      = [ 1  0.99 20   0];
end
cfg.inner.musSDLevel = 0;   % > 0: participant-specific randomised muscle parameters (see loadContext)
cfg.inner.musSeed    = 0;
%% v3 family, agreed 2026-11-02 (set up, not yet run)
%   v3fix  identical to v3, re-run after the Bezier extrapolation fix (Gait2dc_HumoAnkle,
%          2026-10-30); v3 results (results_paper_v3) are kept as the pre-fix record.
%   v3mus  v3fix + one fixed set of randomised muscle parameters per participant
%          (14 parameters x 8 muscles, nominal + 10% SD * |nominal|, as in BioRob 2024 /
%          Dorschky; seed 5000 + participant number). Tests whether adding individuality
%          at the muscle level increases the benefit of personalisation. Sim2 is re-solved
%          with the randomised muscles (stage1_v3).
if strcmp(cfg.variant, 'v3fix')
    cfg.paths.results = fullfile(cfg.paths.repo, 'results_paper_v3fix');
    cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
elseif strcmp(cfg.variant, 'v3mus')
    cfg.paths.results = fullfile(cfg.paths.repo, 'results_paper_v3mus');
    cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
    cfg.inner.musSDLevel = 0.10;
    cfg.inner.musSeed    = 5000;
end

cfg.reduced = false;   % true: no leave-one-out group and no cross-evaluation (own personal + group only)
%% Poggensee & Collins comparison (agreed 2026-11-17)
%   Same inner loop and pipeline as v3fix (nominal muscles), peak torque fixed to
%   0.54 Nm/kg (generic profile of Poggensee & Collins 2021) or 0.65 Nm/kg (average optimised
%   peak torque with that generic profile, Frontiers Robot AI 2024).
%   v3ab054 / v3ab065  angle-based controller, theta as v3 (concavities, onset gap, peak shift)
%   v3tb054 / v3tb065  time-based controller (Zhang 2017 profile, torque fixed):
%                      theta = [peakTime riseTime fallTime] in % of the gait cycle,
%                      default = generic profile [52.9 26.2 9.8] (Poggensee & Collins 2021).
%   Initial guess: default controller at the target torque, from Sim3 in one step
%   (fallback: continuation 25-100% of the target torque from Sim2).
tok = regexp(cfg.variant, '^v3(ab|tb)(\d{3})$', 'tokens', 'once');
if ~isempty(tok)
    cfg.inner.peakTorqueFrac = str2double(tok{2})/100;
    cfg.inner.igFile  = 'ig_default';
    cfg.inner.igSteps = cfg.inner.peakTorqueFrac;
    cfg.reduced = true;   % agreed 2026-11-17: default vs group vs personal only
    cfg.paths.results = fullfile(cfg.paths.repo, ['results_paper_' cfg.variant]);
    cfg.paths.tmp     = fullfile(cfg.paths.results, 'tmp');
    if strcmp(tok{1}, 'tb')
        cfg.theta.ctrl    = 'time';
        cfg.theta.names   = {'peakTime','riseTime','fallTime'};
        cfg.theta.default = [52.9 26.2 9.8];
        cfg.theta.lb      = [40 10  5];
        cfg.theta.ub      = [70 40 25];   % peak time up to 70% (test run: optima at the 65% bound, near toe-off)
    else
        cfg.theta.ctrl    = 'angle';
    end
end

%% Smoke test (BIEXO_TEST=1): tiny design and BO budgets, P1 and P4 only, separate results folder
cfg.test = ~isempty(getenv('BIEXO_TEST'));
if cfg.test
    cfg.design.nSobol = 4; cfg.bo.extraEvalsPersonal = 2; cfg.bo.extraEvalsGroup = 2;
    cfg.paths.results = [cfg.paths.results '_TEST']; cfg.paths.tmp = fullfile(cfg.paths.results, 'tmp');
end

%% Participants (filenames differ between participants)
P = struct('id',{},'num',{},'noExo',{},'unpowered',{},'powered',{},'optimised',{},'deployedSeed',{});
P(end+1) = mk('P1',1,'par1NoExoWalking.mat','par1WithExoBLWalking.mat','par1WithExoDFWalking.mat','par1_ExoOptimized.mat',42);
P(end+1) = mk('P2',2,'par2NoExoWalking.mat','par2BLWithExoWalking.mat','par2DFWithExoWalking.mat','par2_ExoOptimized.mat',99);
P(end+1) = mk('P3',3,'par3_NoExoWalking.mat','par3_ExoBaseline.mat','par3_ExoDefault.mat','par3_ExoOptimized.mat',7);
P(end+1) = mk('P4',4,'par4_NoExoWalking.mat','par4_ExoBaseline.mat','par4_ExoDefault.mat','par4_ExoOptimized.mat',7);
P(end+1) = mk('P5',5,'par5NoExoWalking.mat','par5WithExoWalkingBaseline.mat','par5WithExoWalkingDefaultParameteres.mat','par5_ExoOptimized.mat',99);
P(end+1) = mk('P6',6,'par6_NoExoWalking.mat','par6_ExoBaseline.mat','par6_ExoDefault.mat','par6_ExoOptimized.mat',7);
P(end+1) = mk('P7',7,'par7_NoExoWalking.mat','par7_ExoBaseline.mat','par7_ExoDefault.mat','par7_ExoOptimized.mat',42);
cfg.participants = P;
if cfg.test, cfg.participants = P([1 4]); end
cfg.seeds = [42 7 99 150];

%% Measured hardware values (Experiment 2), one value per participant P1-P7
% Participant-level data are not published. Replace the NaNs to use the
% comparison with the measurements in paper_runs/analysis.m.
nPart = numel(P);
cfg.hw.peakTorque_default   = NaN(1,nPart);  % Nm
cfg.hw.peakTorque_optimised = NaN(1,nPart);  % Nm
cfg.hw.ankleROM_default     = NaN(1,nPart);  % deg
cfg.hw.ankleROM_optimised   = NaN(1,nPart);  % deg
cfg.hw.borg_default         = NaN(1,nPart);
cfg.hw.borg_optimised       = NaN(1,nPart);
end

function s = mk(id,num,n,u,p,o,seed)
s = struct('id',id,'num',num,'noExo',n,'unpowered',u,'powered',p,'optimised',o,'deployedSeed',seed);
end
