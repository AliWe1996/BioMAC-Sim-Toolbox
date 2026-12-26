function summary = boPersonal(cfg, ctx, Xinit, yinit, nTotalExtra, jobDir)
%BOPERSONAL Local BO refinement for one participant, warm-started with all
%   previous evaluations (shared design + thesis optima + earlier BO evals).
%   Every evaluation is written to jobDir as <id>_bo_###.mat (resumable).
vars = optimVars(cfg);
prev = dir(fullfile(jobDir, sprintf('%s_bo_*.mat', ctx.id)));
nPrev = numel(prev);
for k = 1:nPrev
    S = load(fullfile(prev(k).folder, prev(k).name));
    Xinit(end+1,:) = S.out.theta; yinit(end+1,1) = S.out.metCost; %#ok<AGROW>
end
nExtra = max(nTotalExtra - nPrev, 0);
counter = nPrev;
ok = isfinite(yinit) & all(Xinit >= cfg.theta.lb & Xinit <= cfg.theta.ub, 2);   % bayesopt needs in-bound InitialX (v3 default of P3/P4 is outside)
Tinit = array2table(Xinit(ok,:), 'VariableNames', cfg.theta.names);
summary = struct('id', ctx.id, 'nInit', sum(ok), 'nExtra', nExtra);
if nExtra == 0, return; end

    function y = obj(T)
        counter = counter + 1;
        th = T{1, cfg.theta.names};   % order of cfg.theta.names (works for v1-v3)
        id = sprintf('%s_bo_%03d', ctx.id, counter);
        out = BiExoPaper.solveController(cfg, ctx, th, 'unpowered', id, '');
        out.jobId = string(id);
        save(fullfile(jobDir, [id '.mat']), 'out');
        y = out.metCost;   % NaN = failed evaluation (modelled as error by bayesopt)
    end

rng(cfg.bo.seed + ctx.num);
res = bayesopt(@obj, vars, ...
    'InitialX', Tinit, 'InitialObjective', yinit(ok), ...
    'MaxObjectiveEvaluations', height(Tinit) + nExtra, ...
    'AcquisitionFunctionName', 'expected-improvement-plus', ...
    'IsObjectiveDeterministic', false, ...
    'PlotFcn', [], 'Verbose', 0);
summary.bestTheta = table2array(res.XAtMinObjective);
summary.bestCost  = res.MinObjective;
summary.estTheta  = table2array(res.XAtMinEstimatedObjective);
summary.estCost   = res.MinEstimatedObjective;
end

function vars = optimVars(cfg)
for k = numel(cfg.theta.names):-1:1
    vars(k) = optimizableVariable(cfg.theta.names{k}, [cfg.theta.lb(k) cfg.theta.ub(k)]);
end
end
