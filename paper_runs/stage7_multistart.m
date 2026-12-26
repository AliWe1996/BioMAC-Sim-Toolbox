% STAGE 7 (v3 family): multi-start re-evaluation of the final controllers.
%   Starts (same for every controller): 'ig'   = 1 Nm/kg default-controller solution (ctx.X0)
%                                       'pers' = participant's personal-optimum solution (stage 4)
%                                       'grp'  = participant's in-sample group-optimum solution (stage 4)
%   For each (participant, controller) the converged start with the LOWEST inner objective J is kept
%   (never the lowest metabolic cost).
%   Phase A: top-5 personal candidates of each participant (by single-start cost, unique theta) ->
%            personal optimum re-selected as the best multi-start cost among them.
%   Phase B: default, in-sample group, LOO group (stage 6) and all re-selected personal optima on
%            every participant.
%   Output: jobs/ms/*.mat (resumable), analysis/ms_all.csv (every solve), analysis/ms_selected.csv,
%           ms_optima.mat
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant, 'v3'));
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants; nP = numel(P); ids = string({P.id});
for k = 1:nP, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
O = load(fullfile(cfg.paths.results,'optima.mat'));
if ~cfg.reduced, L = readtable(fullfile(cfg.paths.results,'analysis','loo_group_bo.csv'),'TextType','string'); end
S = load(fullfile(cfg.paths.results,'all_unpowered_evals.mat')); A = S.A; clear S
jobDir = fullfile(cfg.paths.results,'jobs','ms'); if ~exist(jobDir,'dir'), mkdir(jobDir); end
% starting solutions
X0 = cell(nP, 3); startNames = ["ig","pers","grp"];
for i = 1:nP
    X0{i,1} = ctxs(i).X0;
    St = load(fullfile(cfg.paths.results, P(i).id, ['res_cross_opt' P(i).id '_on_' P(i).id '.mat'])); X0{i,2} = St.result.X;
    St = load(fullfile(cfg.paths.results, P(i).id, ['res_cross_group_on_' P(i).id '.mat']));        X0{i,3} = St.result.X;
end
clear St
pool = BiExoPaper.startPool(cfg);
opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);

%% Phase A: top-5 personal candidates
JA = table();
for i = 1:nP
    Ai = A(A.participant == ids(i) & A.converged == 1, :);
    [~, o] = sort(Ai.metCost); th = Ai.theta(o,:); [~, u] = unique(round(th, 6), 'rows', 'stable'); th = th(u(1:min(5, numel(u))), :);
    for c = 1:size(th,1)
        for s = 1:3
            JA = [JA; table(string(sprintf('A_%s_c%d_%s', ids(i), c, startNames(s))), i, th(c,:), string(sprintf('cand%d', c)), s, ...
                'VariableNames', {'jobId','pIdx','theta','ctrl','start'})]; %#ok<AGROW>
        end
    end
end
OA = runMS(cfg, ctxs, X0, JA, jobDir, opts);
thetaP = nan(nP, numel(cfg.theta.lb)); costP = nan(nP,1);
SelA = selectBest(OA, JA, ids);
for i = 1:nP
    r = SelA(SelA.participant == ids(i), :); [costP(i), b] = min(r.metCost); thetaP(i,:) = r.theta(b,:);
end

%% Phase B: final controllers on every participant
JB = table();
for i = 1:nP
    if cfg.reduced   % default, group and the participant's own personal optimum only
        C = {"default", BiExoPaper.defaultTheta(cfg, ctxs(i)); "group", O.thetaG; "opt" + ids(i), thetaP(i,:)};
    else
        thL = arrayfun(@(d) L.(sprintf('thetaLOO_%d', d))(L.heldOut == ids(i)), 1:numel(cfg.theta.lb));
        C = {"default", BiExoPaper.defaultTheta(cfg, ctxs(i)); "group", O.thetaG; "looGroup", thL};
        for j = 1:nP, C(end+1,:) = {"opt" + ids(j), thetaP(j,:)}; end %#ok<AGROW>
    end
    for c = 1:size(C,1)
        for s = 1:3
            JB = [JB; table(string(sprintf('B_%s_%s_%s', ids(i), C{c,1}, startNames(s))), i, C{c,2}, string(C{c,1}), s, ...
                'VariableNames', {'jobId','pIdx','theta','ctrl','start'})]; %#ok<AGROW>
        end
    end
end
OB = runMS(cfg, ctxs, X0, JB, jobDir, opts);
SelB = selectBest(OB, JB, ids);

%% save
out = fullfile(cfg.paths.results,'analysis');
ALL = [addInfo(OA, JA, ids, "A"); addInfo(OB, JB, ids, "B")];
c2 = real([ctxs.costSim2]); ALL.red_pct = 100*(c2(ALL.pIdx)' - ALL.metCost)./c2(ALL.pIdx)';
writetable(splitvars(ALL), fullfile(out,'ms_all.csv'));
SelB.red_pct = 100*(c2(SelB.pIdx)' - SelB.metCost)./c2(SelB.pIdx)';
writetable(splitvars(SelB), fullfile(out,'ms_selected.csv'));
save(fullfile(cfg.paths.results,'ms_optima.mat'), 'thetaP', 'costP', 'SelA', 'SelB');
fprintf('Multi-start: %d solves, %.1f%% converged\n', height(ALL), 100*mean(ALL.converged));
disp('STAGE7 MS DONE')

function O = runMS(cfg, ctxs, X0, J, jobDir, opts)
n = height(J); O = cell(n,1);
parfor (k = 1:n, opts)
    f = fullfile(jobDir, J.jobId(k) + ".mat");
    if isfile(f), S = load(f); O{k} = S.out; continue; end
    c = ctxs(J.pIdx(k)); c.X0 = X0{J.pIdx(k), J.start(k)};
    o = BiExoPaper.solveController(cfg, c, J.theta(k,:), 'unpowered', char(J.jobId(k)), '');
    o.jobId = J.jobId(k); parsave(f, o); O{k} = o;
end
O = [O{:}]';
end

function T = addInfo(O, J, ids, phase)
T = J; T.phase = repmat(phase, height(J), 1); T.participant = ids(J.pIdx)';
T.converged = [O.converged]'; T.metCost = [O.metCost]'; T.objTotal = [O.objTotal]';
T.objEffort = [O.objEffort]'; T.tOnset = [O.tOnsetExoTorque]'; T.exoPosWork = [O.exoPosWork]'; T.peakDF = [O.peakDorsiflexion]';
end

function Sel = selectBest(O, J, ids)
T = addInfo(O, J, ids, "");
keys = unique(T(:, {'pIdx','ctrl'}), 'rows');
Sel = table();
for k = 1:height(keys)
    r = T(T.pIdx == keys.pIdx(k) & T.ctrl == keys.ctrl(k), :);
    ok = r.converged == 1 & isfinite(r.objTotal);
    best = struct('start', NaN, 'metCost', NaN, 'objTotal', NaN, 'ig', NaN, 'spreadJ', NaN, 'spreadCost', NaN, 'nConv', sum(ok));
    if any(ok)
        rr = r(ok,:); [~, b] = min(rr.objTotal);
        best.start = rr.start(b); best.metCost = rr.metCost(b); best.objTotal = rr.objTotal(b);
        best.spreadJ = max(rr.objTotal) - min(rr.objTotal); best.spreadCost = max(rr.metCost) - min(rr.metCost);
    end
    g = r(r.start == 1, :); if ~isempty(g) && g.converged == 1, best.ig = g.metCost; end
    Sel = [Sel; table(keys.pIdx(k), ids(keys.pIdx(k)), keys.ctrl(k), r.theta(1,:), best.start, best.nConv, best.metCost, best.objTotal, best.ig, best.spreadJ, best.spreadCost, ...
        'VariableNames', {'pIdx','participant','ctrl','theta','bestStart','nConverged','metCost','objTotal','metCost_igStart','spreadJ','spreadCost'})]; %#ok<AGROW>
end
end

function parsave(f, out) %#ok<INUSD>
save(f, 'out');
end
