function summary = boGroup(cfg, ctxs, Xinit, Yinit, nTotalExtra, jobDir)
%BOGROUP BO of ONE controller for the whole group.
%   Group objective g(theta) = mean_i C_i(theta) / C_i,Sim2  (normalised so that
%   every participant has equal weight). Each evaluation solves all
%   participants in parallel (parfor on the current pool). An evaluation in
%   which any participant fails is treated as a failed evaluation.
%   Xinit: n x 4, Yinit: n x nP raw costs (NaN = failed).
c2 = real([ctxs.costSim2]);
Yinit = real(Yinit);
prev = dir(fullfile(jobDir, sprintf('group_bo_*_%s.mat', ctxs(1).id)));
nPrev = numel(prev);
for k = 1:nPrev
    base = erase(prev(k).name, sprintf('_%s.mat', ctxs(1).id));
    row = nan(1, numel(ctxs)); th = [];
    for i = 1:numel(ctxs)
        f = fullfile(jobDir, sprintf('%s_%s.mat', base, ctxs(i).id));
        if exist(f,'file'), S = load(f); row(i) = S.out.metCost; th = S.out.theta; end
    end
    Xinit(end+1,:) = th; Yinit(end+1,:) = row; %#ok<AGROW>
end
Yinit = real(Yinit);
g = real(mean(Yinit ./ c2, 2));   % NaN if any participant failed
ok = isfinite(g) & all(Xinit >= cfg.theta.lb & Xinit <= cfg.theta.ub, 2);
nExtra = max(nTotalExtra - nPrev, 0);
summary = struct('nInit', sum(ok), 'nExtra', nExtra);
vars = optimVars(cfg);
if nExtra == 0, return; end

rng(cfg.bo.seed);
res = bayesopt(@(T) groupObj(T, cfg, ctxs, c2, jobDir), vars, ...
    'InitialX', array2table(Xinit(ok,:), 'VariableNames', cfg.theta.names), ...
    'InitialObjective', g(ok), ...
    'MaxObjectiveEvaluations', sum(ok) + nExtra, ...
    'AcquisitionFunctionName', 'expected-improvement-plus', ...
    'IsObjectiveDeterministic', false, 'PlotFcn', [], 'Verbose', 0);
summary.bestTheta = table2array(res.XAtMinObjective);
summary.bestG     = res.MinObjective;
end

function y = groupObj(T, cfg, ctxs, c2, jobDir)
counter = numel(dir(fullfile(jobDir, sprintf('group_bo_*_%s.mat', ctxs(1).id)))) + 1;
th = T{1, cfg.theta.names};   % order of cfg.theta.names (works for v1-v3)
base = sprintf('group_bo_%03d', counter);
nP = numel(ctxs);
costs = nan(1, nP);
parfor i = 1:nP
    id = sprintf('%s_%s', base, ctxs(i).id);
    out = BiExoPaper.solveController(cfg, ctxs(i), th, 'unpowered', id, '');
    out.jobId = string(id);
    parsave(fullfile(jobDir, [id '.mat']), out);
    costs(i) = out.metCost;
end
y = real(mean(costs ./ c2));
fprintf('  group eval %d: g = %.4f  [%s]  (%s)\n', counter, y, num2str(th, '%.3f '), char(datetime('now','Format','HH:mm')));
end

function parsave(f, out) %#ok<INUSD>
save(f, 'out');
end

function vars = optimVars(cfg)
for k = numel(cfg.theta.names):-1:1
    vars(k) = optimizableVariable(cfg.theta.names{k}, [cfg.theta.lb(k) cfg.theta.ub(k)]);
end
end
