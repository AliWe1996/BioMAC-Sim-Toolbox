%======================================================================
%> @file runBilevel_BO_P2.m
%> @brief Bilevel wrapper: Bayesian optimisation outer loop, IPOPT inner
%>        loop via bilevelInnerSolve.
%>
%> @details
%> Same signature and return type as runBilevel_P2.m (CMA-ES version).
%> BestSol is a struct with .Position, .Cost and .Step.
%>
%>   - Decision variables: [skewD, skewP, concD, concP] in [-1, 1]
%>   - Acquisition: expected-improvement-plus
%>   - Initial design: nominal Bezier parameters + 9 Latin hypercube points
%>   - Stopping: 200 evaluations, or stagnation if the best cost improves
%>     by less than 1e-4 over 80 iterations
%>   - Failed inner solves return a 1e6 sentinel, mapped to NaN so bayesopt
%>     treats them as failed evaluations
%>   - If bo_history.mat exists and forceColdStart is false, the prior
%>     evaluations are fed back through InitialX and InitialObjective
%>
%> Requires: Statistics and Machine Learning Toolbox.
%======================================================================

function BestSol = runBilevel_BO_P2( ...
    resultWalking, modelFile, trackingDataPath, ...
    targetSpeed, targetDuration, isSymmetric, ...
    resultFileWalking, resultFileExoBase, ...
    logFile, samplesFolder, ...
    exoMass_shank, exoMass_foot, ...
    forceColdStart)

    if nargin < 13 || isempty(forceColdStart)
        forceColdStart = false; 
    end

    %% ── Decision variables ───────────────────────────────────────────────
    nVar  = 2;
    skewD = optimizableVariable('skewDorsi',   [-1, 1], 'Type', 'real');
    skewP = optimizableVariable('skewPlantar', [-1, 1], 'Type', 'real');
    concD = optimizableVariable('concDorsi',   [-1, 1], 'Type', 'real');
    concP = optimizableVariable('concPlantar', [-1, 1], 'Type', 'real');
    optimVars = [concD, concP]; %skewD, skewP, 

    nominalParams = [0.4, 0.0]; %0.0, 0.0, 

    %% ── BO settings ──────────────────────────────────────────────────────
    nInit       = 10;
    maxEvals    = 200;
    stagWindow  = 80;
    stagTol     = 0.0001; 
    rngSeed     = 42;   % edited per run; each participant was run with 7, 42, 99 and 150

    historyFile      = fullfile(samplesFolder, 'bo_history.mat');
    finalResultsFile = fullfile(samplesFolder, 'bo_results.mat');

    %% ──── Warm-start: check for existing checkpoints ─────────────────────
    % bo_history.mat is saved by logBOIteration after every iteration,
    % so it always reflects the latest BO state, even after a crash.
    
    warmStart = false;
    priorX    = table();
    priorObj  = [];
    if exist(historyFile, 'file') && ~forceColdStart
        try
            ckpt = load(historyFile);
            if isfield(ckpt, 'results') && ~isempty(ckpt.results.XTrace)
                priorX    = ckpt.results.XTrace;
                priorObj  = ckpt.results.ObjectiveTrace;
                warmStart = true;
                fprintf(['Warm start loaded from %s:\n', ...
                         '  %d prior evaluations\n', ...
                         '  best cost so far = %.4f\n'], ...
                         historyFile, height(priorX), min(priorObj));
            else
                fprintf(['Checkpoint %s exists but has no usable trace; ', ...
                         'falling back to cold start.\n'], historyFile);
            end
        catch ME
            warning('runBilevel_BO_P2:CheckpointLoad', ...
                    'Failed to load checkpoint %s (%s); falling back to cold start.', ...
                    historyFile, ME.message);
        end
    elseif forceColdStart && exist(historyFile, 'file')
        fprintf('forceColdStart=true: ignoring existing %s\n', historyFile);
    end

    %% ── Initial design ───────────────────────────────────────────────────
    if warmStart
        
        InitialX         = priorX;
        InitialObjective = priorObj;

        if height(InitialX) >= maxEvals
            fprintf(['Warm start already meets maxEvals=%d; ', ...
                     'returning best from checkpoint without further BO.\n'], maxEvals);
            results = ckpt.results;
            BestSol = packBestSol(results, nVar);
            save(finalResultsFile, 'results', 'BestSol');
            plotBOConvergence(results, height(InitialX));
            return;
        end
    else
        rng(rngSeed);
        lhsRaw    = lhsdesign(nInit - 1, nVar);
        lhsScaled = -1 + 2 * lhsRaw;
        initialPoints = [nominalParams; lhsScaled];
        InitialX = array2table(initialPoints, ...
            'VariableNames', {'skewDorsi', 'skewPlantar', 'concDorsi', 'concPlantar'});
        InitialObjective = [];   
        fprintf('BO initial design: %d points (1 nominal + %d LHS)\n', ...
                nInit, nInit - 1);
    end

    %% ── Sample counter (resumes from prior count on warm start) ─────────
    if warmStart
        sampleCounter = height(priorX);
    else
        sampleCounter = 0;
    end

    %% ── Cost function (nested - captures sampleCounter from parent) ─────
    function [obj, constr, userData] = costFn(T)
        sampleCounter = sampleCounter + 1;
        sampleTag = sprintf('bo_iter_%03d', sampleCounter);
        xVec = [T.skewDorsi, T.skewPlantar, T.concDorsi, T.concPlantar];

        metCost = BIOROB2024.bilevelInnerSolve(xVec, ...
            resultWalking, modelFile, trackingDataPath, ...
            targetSpeed, targetDuration, isSymmetric, ...
            resultFileWalking, resultFileExoBase, ...
            logFile, samplesFolder, ...
            exoMass_shank, exoMass_foot, sampleTag);

        if ~isfinite(metCost) || metCost >= 1e5
            obj = NaN;
        else
            obj = metCost;
        end
        constr   = [];
        userData = struct('sampleTag', sampleTag, 'rawCost', metCost);
    end

   
%% ── Output function (saves history, checks stagnation) ──────────────

    function stop = logBOIteration(results, state)
        stop = false;

        
        try
            save(historyFile, 'results');
        catch ME
            fprintf('  [BO log] save failed: %s\n', ME.message);
        end

        % Stagnation check: during active learning (not initial design)
        if strcmp(state, 'iteration')
            obj = results.ObjectiveTrace;   % true per-eval cost, NaN for failures
            n   = numel(obj);

            if n > stagWindow

                runningBest = nan(1, n);
                bestSoFar = Inf;
                for i = 1:n
                    if isfinite(obj(i)) && obj(i) < bestSoFar
                        bestSoFar = obj(i);
                    end
                    runningBest(i) = bestSoFar;
                end

                improvement = runningBest(n - stagWindow) - runningBest(n);
                if isfinite(runningBest(n)) && improvement < stagTol
                    fprintf(['  BO stagnation: best improved by %.4f over ', ...
                        'last %d iterations (< %.4f). Stopping.\n'], ...
                        improvement, stagWindow, stagTol);
                    stop = true;
                end
            end
        end
    end



    %% ── Run BO ──────────────────────────────────────────────────────────
    fprintf('Bayesian optimization start: %s\n', char(datetime('now')));
    if warmStart
        fprintf(['Resuming from checkpoint: %d prior evals, ', ...
                 'continuing toward maxEvals=%d (%d new evals planned).\n'], ...
                 height(priorX), maxEvals, maxEvals - height(priorX));
    end
    fprintf('Budget: max %d evaluations | stop if best gain < %.4f over %d iters\n', ...
            maxEvals, stagTol, stagWindow);

    boArgs = { ...
        'AcquisitionFunctionName',  'expected-improvement-plus', ...
        'IsObjectiveDeterministic', true, ...
        'InitialX',                 InitialX, ...
        'NumSeedPoints',            height(InitialX), ...
        'MaxObjectiveEvaluations',  maxEvals, ...     
        'OutputFcn',                {@logBOIteration}, ...
        'PlotFcn',                  {}, ...   
        'Verbose',                  1};
    if warmStart
        
        boArgs = [boArgs, {'InitialObjective', InitialObjective}];
    end

    results = bayesopt(@costFn, optimVars, boArgs{:});

    fprintf('Bayesian optimization end: %s\n', char(datetime('now')));

    %% ── Pack BestSol in CMA-ES-compatible format ────────────────────────

    BestSol = packBestSol(results, nVar);
    save(finalResultsFile, 'results', 'BestSol');
    fprintf('BO best: [%s], cost = %.4f\n', ...
            num2str(BestSol.Position, '%.4f '), BestSol.Cost);
    fprintf('Full BayesianOptimization object saved to %s\n', finalResultsFile);

    %% ── Convergence plot ────────────────────────────────────────────────
    plotBOConvergence(results, size(InitialX, 1));
end


% ── Subfunctions ────────────────────────────────────────────────────────

function BestSol = packBestSol(results, nVar)

    [bestCost, bestIdx] = min(results.ObjectiveTrace, [], 'omitnan');
    bestRow = results.XTrace(bestIdx, :);
    BestSol.Position = [bestRow.skewDorsi, bestRow.skewPlantar, ...
                        bestRow.concDorsi, bestRow.concPlantar];
    BestSol.Cost = bestCost;
    BestSol.Step = zeros(1, nVar);   
end



function plotBOConvergence(results, nInitial)
figure('Name', 'Bilevel BO convergence');
nEval  = numel(results.ObjectiveTrace);
obs    = results.ObjectiveTrace;

% Recompute best so far 

bestSF = nan(1, nEval);
bestSoFar = Inf;
for i = 1:nEval
    if isfinite(obs(i)) && obs(i) < bestSoFar
        bestSoFar = obs(i);
    end
    bestSF(i) = bestSoFar;
end

finiteMask = isfinite(obs);
plot(find(finiteMask), obs(finiteMask), 'b.', 'MarkerSize', 12); hold on;
plot(1:nEval, bestSF, 'r-', 'LineWidth', 2);


    if any(~finiteMask)
        yMaxFin = max(obs(finiteMask));
        plot(find(~finiteMask), yMaxFin * 1.05 * ones(sum(~finiteMask),1), ...
             'rx', 'MarkerSize', 8, 'LineWidth', 1.2);
    end
    xline(nInitial + 0.5, 'k--', 'Initial design ends');
    xlabel('Evaluation index');
    ylabel('Metabolic cost');
    title('Bayesian optimization convergence');
    if any(~finiteMask)
        legend('Converged samples', 'Best so far', 'Failed samples', ...
               'Location', 'northeast');
    else
        legend('Converged samples', 'Best so far', 'Location', 'northeast');
    end
    grid on;
end