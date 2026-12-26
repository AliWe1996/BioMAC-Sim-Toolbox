% Export everything the paper figures need to plain CSV (results_paper/figdata)
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
out = fullfile(cfg.paths.results, 'figdata'); if ~exist(out,'dir'), mkdir(out); end
P = cfg.participants; nP = numel(P); ids = string({P.id});

% unpowered evaluations of all stages (stage-5 retries override failed key rows)
S = load(fullfile(cfg.paths.results,'all_unpowered_evals.mat')); A = S.A;
T5 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage5'));
T2all = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
cols = {'jobId','participant','tag','trackCond','metCost','converged','failMode','seconds', ...
        'peakExoTorque','tPeakExoTorque','exoNetWork','exoPosWork','ankleROM','peakSoleusAct','peakGastrocAct','message'};
tw = @(T) [T(:,cols), array2table(T.theta, 'VariableNames', cfg.theta.names)];
writetable(tw(A), fullfile(out,'evals_unpowered.csv'));
writetable(tw(T2all(T2all.trackCond ~= "unpowered",:)), fullfile(out,'evals_trackOptimised.csv'));
if height(T5) > 0, writetable(tw(T5), fullfile(out,'evals_retry.csv')); end
S = load(fullfile(cfg.paths.results,'stage4_results.mat')); writetable(tw(S.T4), fullfile(out,'evals_stage4.csv'));

% baselines + contexts
B = table();
for i = 1:nP
    ctx = BiExoPaper.loadContext(cfg, P(i));
    S1 = load(fullfile(cfg.paths.results, P(i).id, 'sim1_no_exo'));
    B = [B; table(ids(i), real(S1.result.problem.getMetabolicCost(S1.result.X)), ctx.costSim2, ctx.costSim3, ctx.igSource, ...
        'VariableNames', {'participant','sim1','sim2','sim3','igSource'})]; %#ok<AGROW>
end
writetable(B, fullfile(out,'baselines.csv'));
O = load(fullfile(cfg.paths.results,'optima.mat'));
writetable(array2table([O.thetaP; O.thetaG], 'VariableNames', cfg.theta.names, 'RowNames', [cellstr(ids) {'group'}]), ...
    fullfile(out,'optima.csv'), 'WriteRowNames', true);
TO = BiExoPaper.thesisOptima(cfg);
writetable([TO(:,{'owner','seed','loggedCost','deployed'}), array2table(TO.theta,'VariableNames',cfg.theta.names)], fullfile(out,'thesis_optima.csv'));

% GP-smoothed landscapes: concDorsi x concPlantar slice through each participant's
% smoothed optimum (skews fixed there), plus 1-D profiles for every parameter
c2 = B.sim2';
lb = cfg.theta.lb; ub = cfg.theta.ub;
rng(3); Ns = 50000; As = lb + rand(Ns,4).*(ub-lb);
g = linspace(-1, 1, 61); [GD, GPl] = meshgrid(g, min(g, ub(4)));
slices = table(); prof = table();
for i = 1:nP
    Ai = A(A.participant == ids(i) & A.converged == 1, :);
    y = 100*(c2(i) - Ai.metCost)/c2(i);
    gp = fitrgp(Ai.theta, y, 'KernelFunction','ardmatern52', 'Standardize', true);
    f = predict(gp, As); [~, b] = max(f); th = As(b,:);
    Xg = [repmat(th(1:2), numel(GD), 1), GD(:), GPl(:)];
    [m, s] = predict(gp, Xg);
    slices = [slices; table(repmat(ids(i), numel(GD), 1), GD(:), GPl(:), m, s, ...
        'VariableNames', {'participant','concDorsi','concPlantar','gpMean','gpSD'})]; %#ok<AGROW>
    for d = 1:4
        X1 = repmat(th, numel(g), 1); X1(:,d) = min(max(g', lb(d)), ub(d));
        [m1, s1] = predict(gp, X1);
        prof = [prof; table(repmat(ids(i), numel(g), 1), repmat(string(cfg.theta.names{d}), numel(g), 1), X1(:,d), m1, s1, ...
            'VariableNames', {'participant','param','value','gpMean','gpSD'})]; %#ok<AGROW>
    end
end
writetable(slices, fullfile(out,'gp_slices_conc.csv'));
writetable(prof, fullfile(out,'gp_profiles.csv'));
copyfile(fullfile(R,'paper_runs','audit_mass.csv'), fullfile(out,'audit_mass.csv'));
copyfile(fullfile(cfg.paths.results,'analysis','*.csv'), out);
disp('EXPORT DONE')
