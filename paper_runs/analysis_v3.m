% ANALYSIS v3: timing optimisation at 1 Nm/kg. Lean version of analysis.m without the
% thesis-optima/H2 parts (those live in the v2 parameter space). Writes CSVs + summary.txt
% to results_paper_v3/analysis; figures are made in Python afterwards.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant, 'v3'));
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants; nP = numel(P); ids = string({P.id});
for k = 1:nP, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
c2 = real([ctxs.costSim2]);
out = fullfile(cfg.paths.results, 'analysis'); if ~exist(out,'dir'), mkdir(out); end
fid = fopen(fullfile(out,'summary.txt'),'w');
lg = @(varargin) logBoth(fid, varargin{:});
red = @(c, i) 100*(c2(i) - c)./c2(i);
mech = {'metCost','peakExoTorque','tOnsetExoTorque','tPeakExoTorque','tOffsetExoTorque','exoPosWork','exoNetWork','ankleROM','peakDorsiflexion'};

T2 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
T3 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage3'));
T5 = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage5'));
S = load(fullfile(cfg.paths.results,'stage4_results.mat')); T4 = S.T4;
O = load(fullfile(cfg.paths.results,'optima.mat'));
A = [T2; T3]; A = A(A.trackCond == "unpowered", :);
lg('v3: peak torque %.2f Nm/kg, Wreg %g, satEps %.2f Nm, tracking %s\n', cfg.inner.peakTorqueFrac, cfg.inner.Wreg, cfg.inner.torqueSatEps, cfg.paths.data);
lg('Solves: stage2 %d (%.1f%% conv), stage3 %d (%.1f%%), stage4 %d (%.1f%%); CPU %.1f h\n', ...
    height(T2), 100*mean(T2.converged), height(T3), 100*mean(T3.converged), height(T4), 100*mean(T4.converged), ...
    sum([T2.seconds; T3.seconds; T4.seconds], 'omitnan')/3600);

%% Default, personal, group per participant (+ realised controller geometry)
rows = table();
for i = 1:nP
    r0 = T2(T2.jobId == ids(i) + "_default", :);
    if ~isempty(T5), r5 = T5(T5.jobId == ids(i) + "_default", :); if ~isempty(r5) && r5.converged, r0 = r5; end, end
    rp = T4(T4.jobId == sprintf('cross_opt%s_on_%s', ids(i), ids(i)), :);
    rg = T4(T4.jobId == sprintf('cross_group_on_%s', ids(i)), :);
    for c = {'default', r0; 'personal', rp; 'group', rg}'
        r = c{2}; if isempty(r), continue; end
        r = r(1,:);
        [sa, ea] = BiExoPaper.controllerGeometry(cfg, ctxs(i), r.theta);
        row = table(ids(i), string(c{1}), r.converged, red(r.metCost, i), 'VariableNames', {'participant','controller','converged','red_pct'});
        row = [row, array2table(r.theta, 'VariableNames', cfg.theta.names)]; %#ok<AGROW>
        row.onsetAngle_deg = sa(1)*180/pi; row.peakAngle_deg = sa(2)*180/pi; row.offsetAngle_deg = ea(2)*180/pi; row.maxDF_sim2_deg = ctxs(i).maxDF*180/pi;
        for m = mech, row.(m{1}) = r.(m{1}); end
        rows = [rows; row]; %#ok<AGROW>
    end
end
rows.peakExoTorque_Nmkg = rows.peakExoTorque ./ arrayfun(@(p) ctxs(ids == p).bodyMass, rows.participant);
writetable(rows, fullfile(out,'controllers_default_personal_group.csv'));
lg('\nDefault / personal / group (reduction vs own Sim2; times in %% GC from the predicted torque):\n%s\n', formattedDisplayText(rows(:, ...
    [{'participant','controller','converged','red_pct'}, cfg.theta.names, {'onsetAngle_deg','peakAngle_deg','peakExoTorque_Nmkg','tOnsetExoTorque','tPeakExoTorque','tOffsetExoTorque','exoPosWork','exoNetWork'}])));

getc = @(c) arrayfun(@(p) rows.red_pct(rows.participant == p & rows.controller == c & rows.converged == 1), ids, 'UniformOutput', false);
pick = @(c) cellfun(@(v) ifel(isempty(v), NaN, v), getc(c));
rd = pick("default"); rp = pick("personal"); rgp = pick("group");
lg('\nMean reduction: default %.1f +/- %.1f %%, group %.1f +/- %.1f %%, personal %.1f +/- %.1f %%\n', ...
    mean(rd,'omitnan'), std(rd,'omitnan'), mean(rgp,'omitnan'), std(rgp,'omitnan'), mean(rp,'omitnan'), std(rp,'omitnan'));
ok = isfinite(rd) & isfinite(rp) & isfinite(rgp);
lg('Paired (n = %d): personal - default %.2f +/- %.2f pp (p = %.4f); group - default %.2f +/- %.2f pp (p = %.4f); personal - group %.2f +/- %.2f pp (p = %.4f)\n', ...
    sum(ok), mean(rp(ok)-rd(ok)), std(rp(ok)-rd(ok)), signrank(rp(ok), rd(ok)), mean(rgp(ok)-rd(ok)), std(rgp(ok)-rd(ok)), signrank(rgp(ok), rd(ok)), ...
    mean(rp(ok)-rgp(ok)), std(rp(ok)-rgp(ok)), signrank(rp(ok), rgp(ok)));
lg('Group optimum theta [%s] = [%s]\n', strjoin(cfg.theta.names, ' '), num2str(O.thetaG, '%.3f '));

%% Comparison with v2 (0.75 Nm/kg, shape parameters)
if strcmp(cfg.variant, 'v3mus')
    f3 = fullfile(cfg.paths.repo, 'results_paper_v3fix', 'analysis', 'controllers_default_personal_group.csv');
    if isfile(f3)
        Q = readtable(f3, 'TextType','string');
        q = @(c) arrayfun(@(p) mean(Q.red_pct(Q.participant == p & Q.controller == c)), ids);
        V3 = table(ids', q("default")', rd', q("group")', rgp', q("personal")', rp', (q("personal") - q("group"))', (rp - rgp)', ...
            'VariableNames', {'participant','v3fix_default','v3mus_default','v3fix_group','v3mus_group','v3fix_personal','v3mus_personal','v3fix_benefit','v3mus_benefit'});
        writetable(V3, fullfile(out,'v3fix_vs_v3mus.csv'));
        lg('\nNominal (v3fix) vs randomised muscles (v3mus), %% reduction and personalisation benefit (pp):\n%s\n', formattedDisplayText(V3));
    end
end
f2 = fullfile(cfg.paths.repo, 'results_paper_v2', 'analysis', 'H1_personal_vs_group.csv');
if isfile(f2)
    H2 = readtable(f2, 'TextType','string'); [~, j] = ismember(ids, H2.participant);
    if all(j > 0)
        V = table(ids', H2.red_default(j), rd', H2.red_groupOpt(j), rgp', H2.red_ownOpt(j), rp', ...
            'VariableNames', {'participant','v2_default','v3_default','v2_group','v3_group','v2_personal','v3_personal'});
        writetable(V, fullfile(out,'v2_vs_v3.csv'));
        lg('\nv2 (0.75 Nm/kg, skew/concavity) vs v3 (1 Nm/kg, concavity + timing), %% reduction:\n%s\n', formattedDisplayText(V));
    end
end

%% Leave-one-out group optimum, selection only (no new solves).
%   For each held-out participant h, the group controller is the candidate with the best
%   mean normalised cost on the OTHER participants; its cost on h is already known because
%   all candidates were evaluated on everyone. (a) Sobol points only: candidates chosen
%   without any information from h. (b) all shared candidates incl. group-BO points
%   (mild leakage: BO proposals used h). The full version with a group BO per held-out
%   participant is stage6_loo_group.m.
Tsh = [T2; T3]; Tsh = Tsh(Tsh.trackCond == "unpowered", :);
key = Tsh.jobId; for i = 1:nP, key = replace(key, ids(i) + "_", ""); key = replace(key, "_" + ids(i), ""); end
Tsh.key = key; uk = unique(Tsh.key); uk = uk(uk ~= "default" & ~startsWith(uk, "bo_"));
C = nan(numel(uk), nP);
for k = 1:numel(uk)
    rk = Tsh(Tsh.key == uk(k) & Tsh.converged == 1, :);
    [ok, j] = ismember(ids, rk.participant); C(k, ok) = rk.metCost(j(ok))';
end
Cn = C ./ c2;
for v = ["sobol", "all"]
    sel = true(numel(uk),1); if v == "sobol", sel = startsWith(uk, "sobol"); end
    looRed = nan(nP,1);
    for h = 1:nP
        o = setdiff(1:nP, h); ok = sel & all(isfinite(Cn(:, o)), 2) & isfinite(Cn(:, h));
        g = mean(Cn(:, o), 2); g(~ok) = inf; [~, b] = min(g);
        looRed(h) = 100*(1 - Cn(b, h));
    end
    L1 = table(ids', looRed, rp', rp' - looRed, 'VariableNames', {'participant','red_looGroup','red_personal','benefit_vs_looGroup_pp'});
    writetable(L1, fullfile(out, "loo_group_" + v + ".csv"));
    lg('\nLeave-one-out group optimum (%s candidates): mean %.2f %%; personal - LOO group %.2f +/- %.2f pp (p = %.4f)\n', v, ...
        mean(looRed,'omitnan'), mean(rp' - looRed,'omitnan'), std(rp' - looRed,'omitnan'), signrank(rp' - looRed));
end

%% Cross-evaluation matrix
M = nan(nP); g = nan(nP,1);
for i = 1:nP
    for j = 1:nP
        r = T4(T4.jobId == sprintf('cross_opt%s_on_%s', ids(j), ids(i)), :);
        if ~isempty(r) && r.converged, M(i,j) = r.metCost; end
    end
    r = T4(T4.jobId == sprintf('cross_group_on_%s', ids(i)), :); if ~isempty(r) && r.converged, g(i) = r.metCost; end
end
Mred = 100*(c2' - M)./c2';
writematrix(Mred, fullfile(out,'cross_matrix_reduction_pct.csv'));
% permutation test: is each participant's own optimum better for them than a random other optimum?
if all(isfinite(diag(Mred)))
    stat = mean(diag(Mred)); nPerm = 10000; cnt = 0; rng(2);
    for k = 1:nPerm, pp = randperm(nP); cnt = cnt + (mean(Mred(sub2ind([nP nP], 1:nP, pp)), 'omitnan') >= stat); end
    offd = Mred; offd(logical(eye(nP))) = NaN;
    lg('\nCross-evaluation: own optimum %.2f %% vs others'' optima %.2f %% (mean); diagonal permutation p = %.4f\n', ...
        stat, mean(offd(:), 'omitnan'), (cnt+1)/(nPerm+1));
end
lg('\nCross-evaluation (%% reduction; rows = evaluated on, cols = controller owner):\n%s\n', ...
    formattedDisplayText(array2table(round([Mred, 100*(c2'-g)./c2'],2), 'RowNames', cellstr(ids), 'VariableNames', [cellstr("opt"+ids) {'group'}])));

%% Landscape: GP surrogate, total-order Sobol indices, near-optimal set
lb = cfg.theta.lb; ub = cfg.theta.ub; nd = numel(lb);
Sob = nan(nP,nd); widths = nan(nP,nd); cvR2 = nan(nP,1); gps = cell(nP,1); rng(1); Nmc = 20000;
for i = 1:nP
    Ai = A(A.participant == ids(i) & A.converged == 1, :);
    inb = all(Ai.theta >= lb & Ai.theta <= ub, 2); Ai = Ai(inb,:);
    y = red(Ai.metCost, i);
    gps{i} = fitrgp(Ai.theta, y, 'KernelFunction','ardmatern52', 'Standardize', true);
    cv = crossval(gps{i}, 'KFold', 5); cvR2(i) = 1 - kfoldLoss(cv)/var(y);
    Am = lb + rand(Nmc,nd).*(ub-lb); Bm = lb + rand(Nmc,nd).*(ub-lb);
    fA = predict(gps{i}, Am); V = var(fA);
    for d = 1:nd, ABd = Am; ABd(:,d) = Bm(:,d); Sob(i,d) = mean((fA - predict(gps{i}, ABd)).^2)/2/V; end
    near = Am(fA >= max(fA) - 0.5, :);
    widths(i,:) = (prctile(near,95) - prctile(near,5)) ./ (ub - lb);
end
L = [table(ids', cvR2, 'VariableNames', {'participant','cvR2'}), array2table(Sob, 'VariableNames', "ST_" + string(cfg.theta.names)), ...
     array2table(widths, 'VariableNames', "w90_" + string(cfg.theta.names))];
writetable(L, fullfile(out,'landscape_sensitivity.csv'));
lg('\nLandscape (total-order Sobol on GP mean; 90%%-width of near-optimal set within 0.5 pp):\n%s\n', formattedDisplayText(L));

% GP-smoothed personal vs group
rng(3); Ns = 50000; As = lb + rand(Ns,nd).*(ub-lb); F = nan(Ns,nP);
for i = 1:nP, F(:,i) = predict(gps{i}, As); end
[~, gS] = max(mean(F,2)); [fBest, bI] = max(F, [], 1); benS = fBest - F(gS,:);
HB = table(ids', fBest', F(gS,:)', benS', 'VariableNames', {'participant','gpRed_personal','gpRed_group','gpBenefit_pp'});
HB = [HB, array2table(As(bI,:), 'VariableNames', "thetaP_" + string(cfg.theta.names))];
writetable(HB, fullfile(out,'gp_smoothed.csv'));
lg('\nGP-smoothed (group theta = [%s]):\n%s\nsmoothed personalisation benefit %.2f +/- %.2f pp (p = %.4f)\n', ...
    num2str(As(gS,:), '%.3f '), formattedDisplayText(HB), mean(benS), std(benS), signrank(benS));
fclose(fid);
disp('ANALYSIS v3 DONE')

function v = ifel(c, a, b)
if c, v = a; else, v = b; end
end

function logBoth(fid, varargin)
fprintf(varargin{:}); fprintf(fid, varargin{:});
end
