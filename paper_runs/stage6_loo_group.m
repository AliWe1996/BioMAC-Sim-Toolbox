% STAGE 6 (v3 family): leave-one-out group optimum with its own group BO.
%   For each held-out participant h:
%     - group BO on the other participants (objective = mean C_i/C_i,Sim2, as in stage 3),
%       warm-started ONLY with the shared Sobol design (no default, no group-BO points
%       of stage 3, which used h), + cfg.bo.extraEvalsGroup evaluations
%     - LOO group controller = best observed group objective among candidates that
%       converged on all other participants
%     - one solve of that controller on h (out-of-sample)
%   Output: analysis/loo_group_bo.csv; solves in jobs/loo/hold_<id>/ (resumable).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant, 'v3'));
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants; nP = numel(P); ids = string({P.id});
for k = 1:nP, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
c2 = real([ctxs.costSim2]);
T2 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
T2 = T2(T2.trackCond == "unpowered" & contains(T2.jobId, "_sobol"), :);
key = T2.jobId; for i = 1:nP, key = replace(key, ids(i) + "_", ""); end
T2.key = key; uk = unique(T2.key);
Xs = nan(numel(uk), numel(cfg.theta.lb)); Ys = nan(numel(uk), nP);
for k = 1:numel(uk)
    rk = T2(T2.key == uk(k), :); Xs(k,:) = rk.theta(1,:);
    [ok, j] = ismember(ids, rk.participant); y = nan(1,nP); y(ok) = rk.metCost(j(ok)); Ys(k,:) = y;
end
O = load(fullfile(cfg.paths.results,'optima.mat'));
S4 = load(fullfile(cfg.paths.results,'stage4_results.mat')); T4 = S4.T4;
BiExoPaper.startPool(cfg);
rows = table();
for h = 1:nP
    o = setdiff(1:nP, h);
    jobDir = fullfile(cfg.paths.results, 'jobs', 'loo', "hold_" + ids(h));
    if ~exist(jobDir,'dir'), mkdir(jobDir); end
    fprintf('[LOO %s] group BO on %s\n', ids(h), strjoin(ids(o), ','));
    BiExoPaper.boGroup(cfg, ctxs(o), Xs, Ys(:,o), cfg.bo.extraEvalsGroup, char(jobDir));
    % candidates: Sobol + this LOO BO
    X = Xs; Y = Ys(:,o);
    d = dir(fullfile(jobDir, sprintf('group_bo_*_%s.mat', ctxs(o(1)).id)));
    for k = 1:numel(d)
        base = erase(d(k).name, sprintf('_%s.mat', ctxs(o(1)).id)); y = nan(1, numel(o)); th = [];
        for j = 1:numel(o)
            f = fullfile(jobDir, sprintf('%s_%s.mat', base, ctxs(o(j)).id));
            if isfile(f), S = load(f); if S.out.converged, y(j) = S.out.metCost; end, th = S.out.theta; end
        end
        X(end+1,:) = th; Y(end+1,:) = y; %#ok<SAGROW>
    end
    g = mean(real(Y) ./ c2(o), 2); g(any(~isfinite(Y),2)) = inf;
    [gBest, b] = min(g); thL = X(b,:);
    % out-of-sample solve on the held-out participant
    f = fullfile(jobDir, "heldout_" + ids(h) + ".mat");
    if isfile(f), S = load(f); out = S.out;
    else
        out = BiExoPaper.solveController(cfg, ctxs(h), thL, 'unpowered', "loo_" + ids(h), ...
            char(fullfile(cfg.paths.results, P(h).id, "res_loo_group_" + ids(h))));
        save(f, 'out');
    end
    rP = T4(T4.jobId == sprintf('cross_opt%s_on_%s', ids(h), ids(h)), :);
    rG = T4(T4.jobId == sprintf('cross_group_on_%s', ids(h)), :);
    red = @(c) 100*(c2(h) - c)/c2(h);
    rows = [rows; table(ids(h), thL, gBest, out.converged, red(out.metCost), red(rG.metCost(1)), red(rP.metCost(1)), ...
        'VariableNames', {'heldOut','thetaLOO','gOthers','converged','red_looGroup','red_groupInSample','red_personal'})]; %#ok<AGROW>
    fprintf('[LOO %s] LOO group %.2f %%, in-sample group %.2f %%, personal %.2f %%\n', ids(h), rows.red_looGroup(end), rows.red_groupInSample(end), rows.red_personal(end));
end
rows.benefit_pp = rows.red_personal - rows.red_looGroup;
writetable(splitvars(rows), fullfile(cfg.paths.results, 'analysis', 'loo_group_bo.csv'));
ok = rows.converged == 1;
fprintf('LOO group BO: personal - LOO group %.2f +/- %.2f pp (n = %d, Wilcoxon p = %.4f); in-sample: %.2f pp\n', ...
    mean(rows.benefit_pp(ok)), std(rows.benefit_pp(ok)), sum(ok), signrank(rows.benefit_pp(ok)), ...
    mean(rows.red_personal(ok) - rows.red_groupInSample(ok)));
disp('STAGE6 LOO DONE')
