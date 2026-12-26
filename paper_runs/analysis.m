% ANALYSIS: H1 (is personalisation worth it?), identifiability, H2 (device mechanics)
% Runs on whatever stages are finished. Writes CSV tables and figures to results_paper/analysis.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
TO = BiExoPaper.thesisOptima(cfg);          % all 28 thesis optima (before subsetting participants)
av = BiExoPaper.available(cfg);
cfg.participants = cfg.participants(av);
for fn = fieldnames(cfg.hw)', cfg.hw.(fn{1}) = cfg.hw.(fn{1})(av); end
P = cfg.participants; nP = numel(P); ids = string({P.id});
out = fullfile(cfg.paths.results, 'analysis'); if ~exist(out,'dir'), mkdir(out); end
fid = fopen(fullfile(out,'summary.txt'),'w'); log = @(varargin) fprintf_both(fid, varargin{:});

%% Baselines: corrected vs thesis
B = table(); 
for i = 1:nP
    ctx = BiExoPaper.loadContext(cfg, P(i));
    S1 = load(fullfile(cfg.paths.results, P(i).id, 'sim1_no_exo')); c1 = S1.result.problem.getMetabolicCost(S1.result.X);
    th = readtable(fullfile(R,'paper_runs','audit_mass.csv'),'Delimiter',';');
    t1 = th.metCost(th.participant == ids(i) & th.sim == "sim1_no_exo_walking");
    t2 = th.metCost(th.participant == ids(i) & th.sim == "sim2_unpowered_walking");
    t3 = th.metCost(th.participant == ids(i) & th.sim == "sim3_powered_default_walking");
    B = [B; table(ids(i), c1, ctx.costSim2, ctx.costSim3, t1, t2, t3, ...
        'VariableNames', {'participant','sim1','sim2','sim3','thesis_sim1','thesis_sim2','thesis_sim3'})]; %#ok<AGROW>
end
B.massEffect_pct = 100*(B.sim2 - B.sim1)./B.sim1;
B.thesis_sim2vs1_pct = 100*(B.thesis_sim2 - B.thesis_sim1)./B.thesis_sim1;
writetable(B, fullfile(out,'baselines.csv'));
log('Baselines (W/kg):\n'); log('%s\n', formattedDisplayText(B));
c2 = B.sim2';

%% Stage 2: thesis controllers and shared design
T2 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
% stage-5 retries of failed key evaluations replace the failed stage-2 rows
T5 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage5'));
for k = 1:height(T5)
    if T5.converged(k) == 1
        T2(T2.jobId == T5.jobId(k), :) = [];
        T2 = [T2; T5(k,:)]; %#ok<AGROW>
        log('Key evaluation %s recovered by %s\n', T5.jobId(k), T5.message(k));
    end
end
U = T2(T2.trackCond == "unpowered", :);
log('Stage 2: %d evaluations, %d converged (%.1f%%)\n', height(U), sum(U.converged), 100*mean(U.converged));
for i = 1:nP
    Ui = U(U.participant == ids(i),:);
    log('  %s: %d/%d converged, median solve %.0f s\n', ids(i), sum(Ui.converged), height(Ui), median(Ui.seconds));
end

% default vs thesis-deployed (predicted, corrected model)
D = table();
for i = 1:nP
    r0 = U(U.jobId == ids(i) + "_default", :);
    dep = TO(TO.owner == ids(i) & TO.deployed, :);
    rd = U(U.jobId == sprintf('%s_thesis_%s_s%d', ids(i), ids(i), dep.seed), :);
    D = [D; table(ids(i), r0.metCost, rd.metCost, c2(i), ...
        r0.peakExoTorque, rd.peakExoTorque, r0.ankleROM, rd.ankleROM, r0.exoNetWork, rd.exoNetWork, ...
        r0.tPeakExoTorque, rd.tPeakExoTorque, r0.peakSoleusAct, rd.peakSoleusAct, ...
        'VariableNames', {'participant','cost_default','cost_deployed','cost_sim2', ...
        'peakTau_default','peakTau_deployed','ROM_default','ROM_deployed','netWork_default','netWork_deployed', ...
        'tPeak_default','tPeak_deployed','sol_default','sol_deployed'})]; %#ok<AGROW>
end
D.red_default_pct  = 100*(D.cost_sim2 - D.cost_default)./D.cost_sim2;
D.red_deployed_pct = 100*(D.cost_sim2 - D.cost_deployed)./D.cost_sim2;
writetable(D, fullfile(out,'default_vs_deployed_predicted.csv'));
log('\nDefault vs thesis-deployed controller, corrected model (prediction):\n%s\n', formattedDisplayText(D(:,{'participant','cost_sim2','cost_default','cost_deployed','red_default_pct','red_deployed_pct'})));

% Thesis seed optima evaluated on every participant: 7 x 28 matrix
M28 = nan(nP, height(TO));
for i = 1:nP
    for t = 1:height(TO)
        r = U(U.jobId == sprintf('%s_thesis_%s_s%d', ids(i), TO.owner(t), TO.seed(t)), :);
        if ~isempty(r) && r.converged, M28(i,t) = r.metCost; end
    end
end
save(fullfile(out,'thesis_cross_matrix.mat'), 'M28', 'TO');
% own-vs-other for thesis controllers: for participant i, mean cost of own 4 seed optima vs others'
ownT = nan(nP,1); othT = nan(nP,1); bestOwnT = nan(nP,1); bestOthT = nan(nP,1);
for i = 1:nP
    own = TO.owner == ids(i);
    ownT(i) = mean(M28(i,own),'omitnan'); othT(i) = mean(M28(i,~own),'omitnan');
    bestOwnT(i) = min(M28(i,own)); bestOthT(i) = min(M28(i,~own));
end
TT = table(ids', ownT, othT, bestOwnT, bestOthT, 'VariableNames', {'participant','meanOwnSeedOptima','meanOtherOptima','bestOwnSeedOptimum','bestOtherOptimum'});
writetable(TT, fullfile(out,'thesis_controllers_own_vs_other.csv'));
log('\nThesis seed optima re-evaluated with the corrected model (own vs other participants'' controllers):\n%s\n', formattedDisplayText(TT));
log('  own < other (mean) in %d/%d participants; Wilcoxon p = %.3f\n', sum(ownT < othT), nP, signrank(ownT, othT));

%% Landscape: GP surrogate, sensitivity, near-optimal set width
A = U;
if isfile(fullfile(cfg.paths.results,'all_unpowered_evals.mat'))
    S = load(fullfile(cfg.paths.results,'all_unpowered_evals.mat')); A = S.A;
end
Sob = nan(nP,4); widths = nan(nP,4); fracNear = nan(nP,1); gpNoise = nan(nP,1); cvR2 = nan(nP,1); gps = cell(nP,1);
rng(1); Nmc = 20000;
for i = 1:nP
    Ai = A(A.participant == ids(i) & A.converged == 1, :);
    X = Ai.theta; y = 100*(c2(i) - Ai.metCost)/c2(i);    % % reduction vs unpowered
    gp = fitrgp(X, y, 'KernelFunction','ardmatern52', 'Standardize', true);
    gps{i} = gp;
    gpNoise(i) = gp.Sigma;
    cv = crossval(gp, 'KFold', 5); cvR2(i) = 1 - kfoldLoss(cv)/var(y);
    % Saltelli/Jansen total-order indices on the GP mean
    lb = cfg.theta.lb; ub = cfg.theta.ub;
    Am = lb + rand(Nmc,4).*(ub-lb); Bm = lb + rand(Nmc,4).*(ub-lb);
    fA = predict(gp, Am); V = var(fA);
    for d = 1:4
        ABd = Am; ABd(:,d) = Bm(:,d);
        Sob(i,d) = mean((fA - predict(gp, ABd)).^2)/2/V;
    end
    % near-optimal set (within 0.5 percentage points of the GP-predicted best)
    fG = predict(gp, Am); best = max(fG);
    near = Am(fG >= best - 0.5, :);
    fracNear(i) = size(near,1)/Nmc;
    widths(i,:) = (prctile(near, 95) - prctile(near, 5)) ./ (ub - lb);
end
L = table(ids', Sob(:,1), Sob(:,2), Sob(:,3), Sob(:,4), widths(:,1), widths(:,2), widths(:,3), widths(:,4), fracNear, gpNoise, cvR2, ...
    'VariableNames', {'participant','ST_skewD','ST_skewP','ST_concD','ST_concP','w90_skewD','w90_skewP','w90_concD','w90_concP','fracNear','gpNoise_pp','cvR2'});
writetable(L, fullfile(out,'landscape_sensitivity.csv'));
log('\nLandscape (GP on all converged evaluations; total-order Sobol; 90%%-width of the near-optimal set [within 0.5 pp]):\n%s\n', formattedDisplayText(L));

%% H1b: GP-smoothed personalisation benefit (guards against selecting on solver roughness)
rng(3); Ns = 50000; lb = cfg.theta.lb; ub = cfg.theta.ub;
As = lb + rand(Ns,4).*(ub-lb);
F = nan(Ns, nP);
for i = 1:nP, F(:,i) = predict(gps{i}, As); end
[~, gS] = max(mean(F,2));
[fBest, bI] = max(F, [], 1);
benS = fBest - F(gS,:);
HB = table(ids', fBest', F(gS,:)', benS', 'VariableNames', {'participant','gpRed_personal','gpRed_group','gpBenefit_pp'});
for d = 1:4, HB.("thetaP_" + cfg.theta.names{d}) = As(bI,d); end
writetable(HB, fullfile(out,'H1_gp_smoothed.csv'));
log('\nH1 GP-smoothed (personal = argmax of own GP mean; group = argmax of mean GP across participants [%s]):\n%s\n', num2str(As(gS,:), '%.3f '), formattedDisplayText(HB));
log('  smoothed benefit mean %.2f pp (SD %.2f, range %.2f to %.2f); Wilcoxon p = %.4f\n', mean(benS), std(benS), min(benS), max(benS), signrank(benS));

%% H1a: like-for-like comparison on the SHARED candidate set (stage 2: Sobol + default + thesis optima)
% Every candidate was evaluated on every participant, so personal and group selection
% use exactly the same information. Group controller must converge for everyone.
key = U.jobId; for i = 1:nP, key = replace(key, ids(i) + "_", ""); end
U.key = key; uk = unique(U.key);
Cs = nan(numel(uk), nP); THs = nan(numel(uk), 4);
for k = 1:numel(uk)
    r = U(U.key == uk(k), :);
    for i = 1:nP
        q = r(r.participant == ids(i), :);
        if ~isempty(q) && q.converged(1) == 1, Cs(k,i) = q.metCost(1); THs(k,:) = q.theta(1,:); end
    end
end
Rs = 100*(c2 - Cs)./c2;                       % % reduction vs own unpowered
allOK = all(isfinite(Rs), 2);
[~, gk] = max(mean(Rs, 2, 'omitnan') .* (allOK./allOK));   % best mean among all-feasible
[ownBest, ownK] = max(Rs, [], 1, 'omitnan');
HS = table(ids', ownBest', Rs(gk,:)', ownBest' - Rs(gk,:)', uk(ownK), ...
    'VariableNames', {'participant','red_personalShared','red_groupShared','benefit_pp','personalKey'});
writetable(HS, fullfile(out,'H1_shared_candidate_set.csv'));
log('\nH1 (shared candidate set, %d controllers, %d feasible for all): group controller = %s [%s]\n%s\n', ...
    numel(uk), sum(allOK), uk(gk), num2str(THs(gk,:), '%.3f '), formattedDisplayText(HS));
log('  benefit mean %.2f pp (SD %.2f); Wilcoxon p = %.4f\n', mean(HS.benefit_pp), std(HS.benefit_pp), signrank(HS.benefit_pp));
% how often does a participant's best shared controller belong to another participant's thesis optimum?
log('  personal best is another participant''s thesis optimum for: %s\n', strjoin(cellstr(ids(contains(HS.personalKey,'thesis_') & ~arrayfun(@(i) contains(HS.personalKey(i), "thesis_"+ids(i)), (1:nP)'))), ', '));
% feasibility: fraction of shared controllers that converge, per participant
log('  convergence on shared set per participant: %s\n', mat2str(round(mean(isfinite(Cs),1),2)));

%% H1: personal vs group optimum (stage 4)
if isfile(fullfile(cfg.paths.results,'stage4_results.mat'))
    S = load(fullfile(cfg.paths.results,'stage4_results.mat')); T4 = S.T4;
    O = load(fullfile(cfg.paths.results,'optima.mat'));
    M = nan(nP, nP); g = nan(nP,1);
    for i = 1:nP
        for j = 1:nP
            r = T4(T4.jobId == sprintf('cross_opt%s_on_%s', ids(j), ids(i)), :);
            if ~isempty(r) && r.converged, M(i,j) = r.metCost; end
        end
        r = T4(T4.jobId == sprintf('cross_group_on_%s', ids(i)), :);
        if ~isempty(r) && r.converged, g(i) = r.metCost; end
    end
    Mred = 100*(c2' - M)./c2';     % % reduction vs own unpowered
    gred = 100*(c2' - g)./c2';
    own = diag(Mred);
    benefit = own - gred;           % percentage points gained by personalising
    offd = Mred; offd(logical(eye(nP))) = NaN;
    transfer = own - mean(offd, 2, 'omitnan');
    rankOwn = nan(nP,1);
    for i = 1:nP, [~, o] = sort(Mred(i,:), 'descend', 'MissingPlacement','last'); rankOwn(i) = find(o == i); end
    H1 = table(ids', own, gred, benefit, mean(offd,2,'omitnan'), transfer, rankOwn, D.red_default_pct, ...
        'VariableNames', {'participant','red_ownOpt','red_groupOpt','personalisationBenefit_pp','red_othersOpt_mean','transferPenalty_pp','rankOfOwnController','red_default'});
    writetable(H1, fullfile(out,'H1_personal_vs_group.csv'));
    writematrix(Mred, fullfile(out,'H1_cross_matrix_reduction_pct.csv'));
    pW = signrank(benefit);
    % permutation test: is the diagonal lower-cost than expected under random assignment?
    stat = mean(own); nPerm = 10000; cnt = 0; rng(2);
    for k = 1:nPerm, pp = randperm(nP); cnt = cnt + (mean(Mred(sub2ind([nP nP], 1:nP, pp))) >= stat); end
    log('\nH1 cross-evaluation (%% reduction vs own unpowered; rows = participant, cols = controller owner):\n%s\n', formattedDisplayText(array2table(round(Mred,2), 'RowNames', cellstr(ids), 'VariableNames', cellstr("opt" + ids))));
    log('Group optimum theta = [%s]\n', num2str(O.thetaG, '%.3f '));
    log('%s\n', formattedDisplayText(H1));
    log('Personalisation benefit: mean %.2f pp (SD %.2f, range %.2f to %.2f); Wilcoxon p = %.4f; diagonal permutation p = %.4f\n', ...
        mean(benefit), std(benefit), min(benefit), max(benefit), pW, (cnt+1)/(nPerm+1));
    log('Optimisation benefit of the group controller over default: mean %.2f pp (n = %d with converged default)\n', mean(gred - D.red_default_pct, 'omitnan'), sum(isfinite(D.red_default_pct)));
    % winner's curse check: observed own-optimum reduction vs GP-smoothed value at the same theta
    gpAtOwn = nan(nP,1); for i = 1:nP, gpAtOwn(i) = predict(gps{i}, O.thetaP(i,:)); end
    log('Own optimum: observed %.2f pp vs GP-smoothed at same theta %.2f pp (mean shrinkage %.2f pp)\n', mean(own), mean(gpAtOwn), mean(own - gpAtOwn));
    writematrix(O.thetaP, fullfile(out,'personal_optima_theta.csv'));

    % figure: cross matrix
    if isempty(getenv('BIEXO_NOFIGS'))   % MATLAB figures crash under batch/Rosetta; paper figures are made in Python
    f = figure('Visible','off','Position',[100 100 520 440]);
    imagesc([Mred, gred]); colorbar; axis image;
    set(gca,'XTick',1:nP+1,'XTickLabel',[cellstr("opt"+ids) {'group'}],'YTick',1:nP,'YTickLabel',cellstr(ids));
    xlabel('Controller'); ylabel('Evaluated on'); title('Predicted reduction vs unpowered (%)');
    for i = 1:nP, rectangle('Position',[i-0.5 i-0.5 1 1],'EdgeColor','k','LineWidth',1.5); end
    exportgraphics(f, fullfile(out,'fig_cross_matrix.pdf')); exportgraphics(f, fullfile(out,'fig_cross_matrix.png'),'Resolution',200); close(f);
    end
end

%% H2: predicted vs measured change (default -> thesis-deployed controller)
H2 = table(ids', D.peakTau_deployed - D.peakTau_default, (cfg.hw.peakTorque_optimised - cfg.hw.peakTorque_default)', ...
    D.ROM_deployed - D.ROM_default, (cfg.hw.ankleROM_optimised - cfg.hw.ankleROM_default)', ...
    D.peakTau_default, cfg.hw.peakTorque_default', ...
    'VariableNames', {'participant','dPeakTau_pred','dPeakTau_meas','dROM_pred','dROM_meas','peakTau_default_pred','peakTau_default_meas'});
writetable(H2, fullfile(out,'H2_pred_vs_meas.csv'));
log('\nH2 predicted vs measured change default -> deployed:\n%s\n', formattedDisplayText(H2));
cc = isfinite(H2.dPeakTau_pred);
log('  sign agreement peak torque %d/%d, ankle ROM %d/%d (complete cases)\n', sum(sign(H2.dPeakTau_pred(cc))==sign(H2.dPeakTau_meas(cc))), sum(cc), sum(sign(H2.dROM_pred(cc))==sign(H2.dROM_meas(cc))), sum(cc));
log('  Spearman rho peak torque %.2f (p %.3f), ROM %.2f (p %.3f)  [complete cases n = %d]\n', corr(H2.dPeakTau_pred, H2.dPeakTau_meas,'Type','Spearman','Rows','complete'), ...
    corrP(H2.dPeakTau_pred, H2.dPeakTau_meas), corr(H2.dROM_pred, H2.dROM_meas,'Type','Spearman','Rows','complete'), corrP(H2.dROM_pred, H2.dROM_meas), sum(isfinite(H2.dPeakTau_pred)));
if isempty(getenv('BIEXO_NOFIGS'))   % MATLAB figures crash under batch/Rosetta; paper figures are made in Python
f = figure('Visible','off','Position',[100 100 760 340]);
subplot(1,2,1); scatter(H2.dPeakTau_meas, H2.dPeakTau_pred, 40, 'filled'); text(H2.dPeakTau_meas+0.5, H2.dPeakTau_pred, cellstr(ids)); xline(0,':'); yline(0,':');
xlabel('Measured \Delta peak torque (Nm)'); ylabel('Predicted \Delta peak torque (Nm)'); grid on;
subplot(1,2,2); scatter(H2.dROM_meas, H2.dROM_pred, 40, 'filled'); text(H2.dROM_meas+0.2, H2.dROM_pred, cellstr(ids)); xline(0,':'); yline(0,':');
xlabel('Measured \Delta ankle ROM (deg)'); ylabel('Predicted \Delta ankle ROM (deg)'); grid on;
exportgraphics(f, fullfile(out,'fig_H2.pdf')); exportgraphics(f, fullfile(out,'fig_H2.png'),'Resolution',200); close(f);
end

fclose(fid);
disp('ANALYSIS DONE')

function fprintf_both(fid, varargin)
fprintf(varargin{:}); fprintf(fid, varargin{:});
end
function p = corrP(a, b)
[~, p] = corr(a, b, 'Type', 'Spearman', 'Rows', 'complete');
end
