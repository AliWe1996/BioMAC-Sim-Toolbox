function p = provenance(cfg, ctx)
%PROVENANCE  Record the code and input state behind an evaluation.
%
%   p = StableBilevel.provenance(cfg, ctx)
%
%   The reproducibility investigation stalled because the original logs held
%   only theta and cost: re-solving logged parameter sets gave costs offset
%   by +0.107 +/- 0.043 W/kg, and with order and solver state ruled out there
%   was no way to tell WHICH input had drifted. These fields turn that class
%   of problem into a diff.

p = struct();
p.timestamp = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

%% ── Code state ──────────────────────────────────────────────────────────────
p.gitRepo    = gitSha(cfg.paths.repo);
tbx = fileparts(fileparts(fileparts(which('Collocation'))));
p.toolboxPath = tbx;
p.gitToolbox  = gitSha(tbx);
p.matlab      = version;

%% ── Numeric inputs that define the problem ──────────────────────────────────
p.bodyMass       = ctx.bodyMass;
p.bodyHeight     = ctx.bodyHeight;
p.targetSpeed    = ctx.targetSpeed;
p.targetDuration = ctx.targetDuration;
p.startAngle     = ctx.startAngle;
p.endAngle       = ctx.endAngle;
p.costSim2       = NaN;   % filled by buildBaseline after this call if wanted

%% ── Input file hashes ───────────────────────────────────────────────────────
if cfg.provenance.hashInputs
    p.hashTracking     = md5(ctx.trackingPath);
    p.hashInitialGuess = md5([ctx.initialGuessFile '.mat']);
    p.hashModelFile    = md5(which(cfg.paths.modelFile));
else
    p.hashTracking = ''; p.hashInitialGuess = ''; p.hashModelFile = '';
end

%% ── Solver settings ─────────────────────────────────────────────────────────
p.ipoptTol = cfg.inner.ipoptTol;
p.maxIter  = cfg.inner.maxIter;
p.Wtrack   = cfg.inner.Wtrack;
end


% ==========================================================================
function s = gitSha(folder)
s = 'unknown';
if isempty(folder) || ~isfolder(folder), return; end
[st, out] = system(sprintf('git -C "%s" rev-parse --short HEAD 2>/dev/null', folder));
if st == 0 && ~isempty(strtrim(out))
    s = strtrim(out);
    [~, dirty] = system(sprintf('git -C "%s" status --porcelain 2>/dev/null', folder));
    if ~isempty(strtrim(dirty)), s = [s '-dirty']; end
end
end


% ==========================================================================
function h = md5(file)
h = '';
if isempty(file) || ~isfile(file), return; end
if ismac
    [st, out] = system(sprintf('md5 -q "%s"', file));
else
    [st, out] = system(sprintf('md5sum "%s"', file));
    out = regexp(out, '^\S+', 'match', 'once');
end
if st == 0, h = strtrim(out); end
end
