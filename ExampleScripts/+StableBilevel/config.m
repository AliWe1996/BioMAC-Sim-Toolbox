function cfg = config(varargin)
%CONFIG  Central configuration for the stabilised bilevel campaign.
%
%   cfg = StableBilevel.config()
%   cfg = StableBilevel.config('Name', value, ...)
%
%   All paths are derived from the location of this file, so the repository
%   can be moved or renamed without editing any code. Participants are
%   discovered automatically from the contents of the data folder, so adding
%   an eighth participant means dropping their files in and nothing else.
%
%   Name/value pairs override any leaf field using dotted notation, e.g.
%       cfg = StableBilevel.config('bo.maxEvaluations', 60, ...
%                                  'participants.include', {'P4','P7'});
%
%   ---------------------------------------------------------------------
%   CHANGES RELATIVE TO THE THESIS PIPELINE
%   ---------------------------------------------------------------------
%   CHANGE 1 (2-D search) ........ cfg.bo.freeParams / cfg.bo.fixedParams
%   CHANGE 2 (shared design) ..... cfg.bo.nInitial / cfg.bo.designSeed
%   CHANGE 3 (equal budgets) ..... cfg.bo.maxEvaluations / cfg.bo.stagnation
%   CHANGE 4 (GP smoothing) ...... cfg.bo.isDeterministic
%   CHANGE 5 (pooled selection) .. see StableBilevel.selectController
%   CHANGE 6 (tighter inner tol) . cfg.inner.ipoptTol
%   CHANGE 7 (feasibility model) . cfg.bo.fitErrorModel
%   ---------------------------------------------------------------------

%% ── Paths (derived, never hard-coded) ───────────────────────────────────────
here          = fileparts(mfilename('fullpath'));          % .../+StableBilevel
cfg.paths.repo = fileparts(fileparts(here));               % repo root
cfg.paths.data     = fullfile(cfg.paths.repo, 'data', 'ExoBilevel');
cfg.paths.results  = fullfile(cfg.paths.repo, 'results_stable');
cfg.paths.modelFile = 'gait2dc_par.xls';                   % resolved on path

%% ── Inner loop ──────────────────────────────────────────────────────────────
cfg.inner.exoMassShank   = 0.7;      % kg, half of the 1.4 kg device
cfg.inner.exoMassFoot    = 0.7;
cfg.inner.peakTorqueFrac = 0.75;     % Nm per kg body mass
cfg.inner.minTorque      = 0.5;      % Nm
cfg.inner.Wtrack         = 1;
cfg.inner.isSymmetric    = 1;
cfg.inner.maxIter        = 2000;

% CHANGE 6: tighter IPOPT tolerance. The objective's local roughness varied
% ~55x across participants (0.0009-0.0508 W/kg) and tracked GP fit quality
% almost exactly, which is consistent with IPOPT terminating at varying
% distances from the local optimum. Tightening the tolerance attacks that at
% the root and makes the outer loop better conditioned for every participant.
% Leave empty to use the solver default (i.e. reproduce thesis behaviour).
% Suggested sweep before committing: [] -> 1e-7 -> 1e-8.
cfg.inner.ipoptTol = 1e-7;

% Cost above which a "converged" solve is treated as degenerate. Five solves
% in the original campaign returned 'optimal' with costs up to 21.3 W/kg.
cfg.inner.maxPlausibleCost = 6.0;

%% ── Outer loop (Bayesian optimisation) ──────────────────────────────────────

% CHANGE 1 -------------------------------------------------------------------
% Drop from 4-D to 2-D. Justification from the search-history analysis:
%   total-order Sobol   concDorsi 0.60, concPlantar 0.43, skewDorsi 0.11,
%                       skewPlantar 0.02
%   near-optimal width  skews 0.87 and 0.73 of the search range;
%                       concavities 0.39 and 0.27
%   sign stability      concPlantar 7/7 participants, each skew 1/7
% The skews are flat directions. They are the reason different seeds land on
% very different parameter vectors at near-identical cost, so removing them
% removes the main source of seed disagreement AND makes the same evaluation
% budget far denser. Set freeParams to all four to reproduce the thesis.
cfg.bo.freeParams = {'concDorsi', 'concPlantar'};
cfg.bo.fixedParams = struct('skewDorsi', 0, 'skewPlantar', 0);
cfg.bo.bounds = [-1, 1];

% CHANGE 2 -------------------------------------------------------------------
% One shared, larger initial design. bayesopt's default NumSeedPoints is 4,
% which in 4-D leaves the GP essentially unconstrained for the first several
% iterations - a large part of why seeds diverged. Here every seed evaluates
% the SAME quasi-random design (fixed designSeed, independent of the run
% seed), so seeds differ only in acquisition randomness and become genuinely
% comparable. Rule of thumb ~10 points per dimension.
cfg.bo.nInitial   = 24;
cfg.bo.designSeed = 20260101;   % fixed: identical design across all runs
cfg.bo.designType = 'sobol';    % 'sobol' | 'lhs' | 'random'

% CHANGE 3 -------------------------------------------------------------------
% Equal budgets for every run. In the thesis the stagnation stop produced
% evaluation counts from 89 to 200 (P2: seed 42 got 2.2x the budget of seed
% 150), and the selection rule then compared "best cost found" across runs
% that had searched for different lengths. Fixed budget, no early stop.
cfg.bo.maxEvaluations = 150;    % TOTAL, including the nInitial design points
cfg.bo.stagnation     = false;  % never enable for cross-seed comparison

% CHANGE 4 -------------------------------------------------------------------
% Let the GP smooth instead of interpolate. The inner solve is deterministic
% in theta, so 'true' is technically correct - but the objective is also
% rough, and forcing exact interpolation makes the GP fit that roughness as
% signal. Fitting surrogates to the original logs with a near-zero noise
% floor gave NEGATIVE cross-validated R2 for P5, P6 and P7; raising the noise
% floor moved P7 from -0.63 to +0.68. The same pathology degrades the
% acquisition function inside the loop.
cfg.bo.isDeterministic = false;

% CHANGE 7 -------------------------------------------------------------------
% Model the failures. 31% of solves failed and the failures are strongly
% non-random in theta (plantar concavity top quartile 56% convergence vs 79%
% in the bottom quartile). Returning NaN plus fitting an error model lets the
% acquisition function steer away from the infeasible region instead of
% spending budget there.
cfg.bo.fitErrorModel = true;

cfg.bo.acquisition       = 'expected-improvement-plus';
cfg.bo.explorationRatio  = 0.5;
cfg.bo.seeds             = [42, 7, 99, 150];
cfg.bo.verbose           = 1;

%% ── Participants (auto-discovered) ──────────────────────────────────────────
cfg.participants.include = {};     % empty = all discovered
cfg.participants.list    = discoverParticipants(cfg.paths.data);

%% ── Provenance ──────────────────────────────────────────────────────────────
% Recorded with every evaluation. The reproducibility investigation stalled
% because the logs held only theta and cost; with these fields a future
% mismatch is a diff rather than a bisection.
cfg.provenance.record      = true;
cfg.provenance.hashInputs  = true;   % md5 of tracking data and initial guess
cfg.provenance.gitRepos    = {cfg.paths.repo};

%% ── Apply overrides ─────────────────────────────────────────────────────────
for k = 1:2:numel(varargin)
    cfg = setDotted(cfg, varargin{k}, varargin{k+1});
end

if ~isempty(cfg.participants.include)
    keep = ismember({cfg.participants.list.id}, cfg.participants.include);
    cfg.participants.list = cfg.participants.list(keep);
end

end % config


% ==========================================================================
function P = discoverParticipants(dataFolder)
%DISCOVERPARTICIPANTS  Find each participant's three trials by filename.
%
%   Replaces the hand-maintained filename table. The naming in data/ExoBilevel
%   is inconsistent across participants - all of
%       par1WithExoBLWalking, par2BLWithExoWalking, par3_ExoBaseline,
%       par5WithExoWalkingBaseline
%   denote the same condition - so classification is by keyword, not pattern.

P = struct('id', {}, 'number', {}, 'noExo', {}, 'unpowered', {}, 'powered', {});

if ~isfolder(dataFolder)
    warning('StableBilevel:noData', 'Data folder not found: %s', dataFolder);
    return
end

files = dir(fullfile(dataFolder, 'par*.mat'));
if isempty(files), return; end

nums = zeros(numel(files), 1);
for k = 1:numel(files)
    tok = regexp(files(k).name, '^par_?(\d+)', 'tokens', 'once');
    if isempty(tok), nums(k) = NaN; else, nums(k) = str2double(tok{1}); end
end

for n = unique(nums(~isnan(nums)))'
    mine = files(nums == n);
    entry = struct('id', sprintf('P%d', n), 'number', n, ...
                   'noExo', '', 'unpowered', '', 'powered', '');
    for k = 1:numel(mine)
        nm = lower(strrep(mine(k).name, '_', ''));
        % Order matters: test 'noexo' before the powered/unpowered keywords.
        if contains(nm, 'noexo')
            entry.noExo = mine(k).name;
        elseif contains(nm, 'default') || contains(nm, 'df')
            entry.powered = mine(k).name;
        elseif contains(nm, 'baseline') || contains(nm, 'bl')
            entry.unpowered = mine(k).name;
        end
    end
    if isempty(entry.noExo) || isempty(entry.unpowered) || isempty(entry.powered)
        warning('StableBilevel:incompleteParticipant', ...
                ['%s is missing a trial (noExo="%s", unpowered="%s", ' ...
                 'powered="%s") and will be skipped.'], ...
                entry.id, entry.noExo, entry.unpowered, entry.powered);
        continue
    end
    P(end+1) = entry; %#ok<AGROW>
end
end


% ==========================================================================
function s = setDotted(s, name, value)
%SETDOTTED  Assign into a nested struct using 'a.b.c' notation.
parts = strsplit(name, '.');
if ~isfield(s, parts{1}) && numel(parts) > 1
    error('StableBilevel:badOverride', 'Unknown config field: %s', name);
end
if numel(parts) == 1
    s.(parts{1}) = value;
else
    s.(parts{1}) = setDotted(s.(parts{1}), strjoin(parts(2:end), '.'), value);
end
end
