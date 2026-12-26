function runCampaign(varargin)
%RUNCAMPAIGN  Run the stabilised bilevel optimisation over all participants.
%
%   StableBilevel.runCampaign()
%   StableBilevel.runCampaign('participants.include', {'P4'}, ...
%                             'bo.maxEvaluations', 40)
%
%   Iterates every discovered participant and every seed. No participant
%   needs to be fixed by hand and no path is hard-coded. Fully resumable:
%   completed (participant, seed) runs are skipped, and a partially finished
%   run resumes from its logged evaluations.
%
%   Run from the MATLAB console, not through an MCP bridge - a full campaign
%   is tens of hours.
%
%   SMOKE TEST (about 20 minutes, one participant, tiny budget):
%       StableBilevel.runCampaign('participants.include', {'P4'}, ...
%                                 'bo.seeds', 42, ...
%                                 'bo.nInitial', 6, ...
%                                 'bo.maxEvaluations', 10);

cfg = StableBilevel.config(varargin{:});

addpath(genpath(cfg.paths.repo));
if ~exist(cfg.paths.results, 'dir'), mkdir(cfg.paths.results); end

P = cfg.participants.list;
if isempty(P)
    error('StableBilevel:noParticipants', ...
          'No complete participants found in %s', cfg.paths.data);
end

fprintf('\n=====================================================\n');
fprintf('STABILISED BILEVEL CAMPAIGN\n');
fprintf('=====================================================\n');
fprintf('participants : %s\n', strjoin({P.id}, ', '));
fprintf('seeds        : %s\n', mat2str(cfg.bo.seeds));
fprintf('search space : %s  (CHANGE 1)\n', strjoin(cfg.bo.freeParams, ', '));
fprintf('initial design: %d shared points, seed %d  (CHANGE 2)\n', ...
        cfg.bo.nInitial, cfg.bo.designSeed);
fprintf('budget       : %d evaluations, no early stop  (CHANGE 3)\n', ...
        cfg.bo.maxEvaluations);
fprintf('GP smoothing : IsObjectiveDeterministic = %d  (CHANGE 4)\n', ...
        cfg.bo.isDeterministic);
fprintf('IPOPT tol    : %s  (CHANGE 6)\n', mat2str(cfg.inner.ipoptTol));
fprintf('error model  : %d  (CHANGE 7)\n', cfg.bo.fitErrorModel);
fprintf('results      : %s\n\n', cfg.paths.results);

% CHANGE 2: the design is built ONCE, outside the seed loop, so every run of
% every participant starts from identical points.
design = StableBilevel.initialDesign(cfg);

campaignStart = tic;

for iP = 1:numel(P)
    participant = P(iP);
    fprintf('\n===== %s (%d of %d) =====\n', participant.id, iP, numel(P));

    try
        ctx = StableBilevel.buildBaseline(cfg, participant);
    catch ME
        warning('StableBilevel:baselineFailed', ...
                'Baseline failed for %s: %s -- skipping.', ...
                participant.id, ME.message);
        continue
    end

    for seed = cfg.bo.seeds(:)'
        logFile = fullfile(ctx.outDir, sprintf('bo_log_seed%d.csv', seed));
        doneFile = fullfile(ctx.outDir, sprintf('bo_done_seed%d.mat', seed));

        if exist(doneFile, 'file')
            fprintf('  [%s seed %d] already complete, skipping\n', ...
                    participant.id, seed);
            continue
        end

        fprintf('\n  --- %s, seed %d ---\n', participant.id, seed);
        t0 = tic;
        try
            res = runOneSeed(cfg, ctx, seed, design, logFile);
            save(doneFile, 'res', '-v7.3');
            fprintf('  [%s seed %d] done in %.1f h | best %.4f W/kg | %s\n', ...
                    participant.id, seed, toc(t0)/3600, res.bestCost, ...
                    mat2str(round(res.bestTheta, 4)));
        catch ME
            warning('StableBilevel:seedFailed', ...
                    '%s seed %d failed: %s', participant.id, seed, ME.message);
        end
    end
end

fprintf('\nCampaign finished in %.1f h.\n', toc(campaignStart)/3600);
fprintf('Next: StableBilevel.analyseStability(''%s'')\n', cfg.paths.results);
end


% ==========================================================================
function res = runOneSeed(cfg, ctx, seed, design, logFile)
%RUNONESEED  One Bayesian optimisation run.

nFree = numel(cfg.bo.freeParams);

vars = [];
for k = 1:nFree
    vars = [vars, optimizableVariable(cfg.bo.freeParams{k}, ...
                                      cfg.bo.bounds, 'Type', 'real')]; %#ok<AGROW>
end

% CHANGE 2: shared initial design, passed as InitialX. The seed therefore
% affects only the acquisition-function restarts, never the starting points.
InitialX = array2table(design, 'VariableNames', cfg.bo.freeParams);

evalCount = 0;
objFcn = @(tbl) objectiveWrapper(tbl);

rng(seed);   % affects acquisition restarts only

% CHANGE 3: MaxObjectiveEvaluations is the ONLY stopping rule. No stagnation
% OutputFcn is installed, so every run gets an identical budget.
results = bayesopt(objFcn, vars, ...
    'InitialX',                   InitialX, ...
    'MaxObjectiveEvaluations',    cfg.bo.maxEvaluations, ...
    'AcquisitionFunctionName',    cfg.bo.acquisition, ...
    'ExplorationRatio',           cfg.bo.explorationRatio, ...
    'IsObjectiveDeterministic',   cfg.bo.isDeterministic, ...  % CHANGE 4
    'FitModels',                  true, ...
    'Verbose',                    cfg.bo.verbose, ...
    'PlotFcn',                    [], ...
    'UseParallel',                false);

[bestTheta, bestCost] = bestFromLog(logFile, cfg);

res = struct('participant', ctx.id, 'seed', seed, ...
             'bestTheta', bestTheta, 'bestCost', bestCost, ...
             'nEvaluations', evalCount, 'logFile', logFile, ...
             'bayesResults', results, 'provenance', ctx.provenance, ...
             'cfg', cfg);

    % ---- nested so it can see cfg, ctx, seed, evalCount ------------------
    function cost = objectiveWrapper(tbl)
        evalCount = evalCount + 1;
        theta = StableBilevel.expandTheta(cfg, tbl);
        r = StableBilevel.innerSolve(cfg, ctx, theta);

        StableBilevel.appendLog(logFile, cfg, ctx, seed, evalCount, r);

        fprintf('    %3d/%3d  [%6.3f %6.3f %6.3f %6.3f]  ', ...
                evalCount, cfg.bo.maxEvaluations, theta);
        if r.converged
            fprintf('%.4f W/kg  (%s, %d it, %.0fs)\n', ...
                    r.metCost, r.failMode, r.nIter, r.seconds);
        else
            fprintf('FAILED    (%s, %.0fs)\n', r.failMode, r.seconds);
        end

        % CHANGE 7: NaN, not a large penalty. With fitErrorModel enabled
        % bayesopt learns where the inner solve is infeasible and stops
        % spending budget there.
        cost = r.metCost;
        if isnan(cost) && ~cfg.bo.fitErrorModel
            cost = 1e6;
        end
    end
end


% ==========================================================================
function [theta, cost] = bestFromLog(logFile, cfg)
theta = nan(1, 4); cost = NaN;
if ~exist(logFile, 'file'), return; end
T = readtable(logFile, 'Delimiter', ';');
T = T(T.converged == 1 & T.metCost < cfg.inner.maxPlausibleCost, :);
if height(T) == 0, return; end
[cost, i] = min(T.metCost);
theta = [T.skewDorsi(i), T.skewPlantar(i), T.concDorsi(i), T.concPlantar(i)];
end
