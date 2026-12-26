% TEST (2026-11-19): does a weaker tracking term (freer gait) make the response to the controller
% more individual?  Time-based controller at 0.54 Nm/kg (v3tb054 settings), P2/P4/P6.
%   Tracking weight W in {1, 0.1, 0.01}. For every W: unpowered reference (Sim2) re-solved with W,
%   initial guess = generic profile solved from that Sim2, then a fixed grid
%   peakTime {50 53 56 59 62 65} x riseTime {20 30 40 50} (fallTime 10, onset >= 0), each from two
%   starts (IG_W, Sim2_W); the converged start with the lowest inner objective J is kept.
%   Per W: personal best grid point, group best grid point (mean normalised cost), benefit.
% Output: results_test_tracking/{baselines,grid}.csv, summary.txt
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R)); rmpath(genpath(fullfile(R,'paper_runs','logs')));
setenv('BIEXO_VARIANT','v3tb054'); cfg0 = BiExoPaper.config();
OUT = fullfile(R,'results_test_tracking'); if ~exist(OUT,'dir'), mkdir(OUT); end
cfg0.paths.tmp = fullfile(OUT,'tmp'); if ~exist(cfg0.paths.tmp,'dir'), mkdir(cfg0.paths.tmp); end
Ws = [1 0.1 0.01]; pids = ["P2","P4","P6"];
P = cfg0.participants; P = P(ismember(string({P.id}), pids));
for k = 1:numel(P), ctx0(k) = BiExoPaper.loadContext(cfg0, P(k)); end %#ok<SAGROW>
generic = [52.9 26.2 9.8];
[pk, rs] = meshgrid([50 53 56 59 62 65], [20 30 40 50]); G = [pk(:) rs(:) 10*ones(numel(pk),1)];
G = G(G(:,1) - G(:,2) >= 0, :);
logf = fullfile(OUT,'summary.txt'); lg = @(varargin) logline(logf, varargin{:});
pool = BiExoPaper.startPool(cfg0);

%% (1) baselines per (W, participant): Sim2_W and IG_W
B = cell(numel(Ws)*numel(P),1); combos = [repelem((1:numel(Ws))',numel(P)) repmat((1:numel(P))',numel(Ws),1)];
parfor c = 1:size(combos,1)
    w = Ws(combos(c,1)); k = combos(c,2); cfg = cfg0; cfg.inner.Wtrack = w; ctx = ctx0(k); id = ctx.id;
    wt = sprintf('W%03d', round(1000*w));   % no dots in file names (save() would treat '.1_sim2' as an extension)
    f2 = fullfile(OUT, sprintf('%s_%s_sim2', id, wt)); fi = fullfile(OUT, sprintf('%s_%s_ig', id, wt));
    S = load(fullfile(cfg.paths.results, id, 'sim2_unpowered')); X2 = S.result.X; S = [];
    if ~isfile([f2 '.mat'])
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, ctx.files.unpowered));
        model = Gait2dc(cfg.modelFile, ctx.bodyHeight, ctx.bodyMass); model.setExtraMass(cfg.inner.exoMassRows);
        pr = BiExoPaper.buildProblem(cfg, model, td, ctx.targetSpeed, ctx.targetDuration, X2, [f2 '_build'], 0);
        model.setExtraMass(cfg.inner.exoMassRows);
        sol = IPOPT(); sol.setOptionField('max_iter', 2*cfg.inner.maxIter); sol.setOptionField('print_level', 0);
        r = sol.solve(pr);
        if any(r.info.status == [0 1]), r.save(f2); end
    end
    row = struct('W', w, 'participant', string(id), 'sim2', NaN, 'sim2J', NaN, 'igCost', NaN, 'igRed', NaN, 'igTrackAngles', NaN, 'sim2TrackAngles', NaN);
    if isfile([f2 '.mat'])
        S = load(f2); r2 = S.result; S = [];
        row.sim2 = real(r2.problem.getMetabolicCost(r2.X));
        c2 = ctx; c2.X0 = r2.X;
        [o, ~] = BiExoPaper.solveController(cfg, c2, generic, 'unpowered', ['ig_' wt], fi);
        row.igCost = o.metCost; row.igRed = 100*(1 - o.metCost/row.sim2); row.igTrackAngles = o.objTrackAngles;
    end
    B{c} = row;
end
Bt = struct2table([B{:}]'); writetable(Bt, fullfile(OUT,'baselines.csv')); disp(Bt)

%% (2) grid jobs: (W, participant, theta, start)
J = table();
for c = 1:size(combos,1)
    w = Ws(combos(c,1)); k = combos(c,2); id = string(ctx0(k).id);
    for g = 1:size(G,1), for s = 1:2
        J = [J; table(w, k, id, G(g,:), s, 'VariableNames', {'W','k','participant','theta','start'})]; %#ok<AGROW>
    end, end
end
J = [J; table(repelem(Ws(:),numel(P)*2), repmat(repelem((1:numel(P))',2),numel(Ws),1), repmat(repelem(pids(:),2),numel(Ws),1), ...
    repmat(generic, numel(Ws)*numel(P)*2, 1), repmat([1;2], numel(Ws)*numel(P), 1), 'VariableNames', {'W','k','participant','theta','start'})];
O = cell(height(J),1); opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
parfor (j = 1:height(J), opts)
    w = J.W(j); k = J.k(j); cfg = cfg0; cfg.inner.Wtrack = w; ctx = ctx0(k); id = ctx.id;
    sfx = 'ig'; if J.start(j) == 2, sfx = 'sim2'; end
    sf = fullfile(OUT, sprintf('%s_W%03d_%s', id, round(1000*w), sfx));
    if ~isfile([sf '.mat']), O{j} = struct('metCost', NaN, 'objTotal', NaN, 'converged', 0, 'objTrackAngles', NaN, 'ankleROM', NaN, 'exoPosWork', NaN); continue; end
    S = load(sf); ctx.X0 = S.result.X; S = [];
    o = BiExoPaper.solveController(cfg, ctx, J.theta(j,:), 'unpowered', sprintf('g%d', j), '');
    O{j} = struct('metCost', o.metCost, 'objTotal', o.objTotal, 'converged', o.converged, 'objTrackAngles', o.objTrackAngles, 'ankleROM', o.ankleROM, 'exoPosWork', o.exoPosWork);
end
Ot = struct2table([O{:}]'); J = [J Ot]; writetable(splitvars(J), fullfile(OUT,'grid_all.csv'));

%% (3) select best start (lowest J) and summarise
lg('\n=== Tracking-weight test %s ===\n', string(datetime('now')));
S = table();
for w = Ws
    lg('\nW = %g\n', w);
    gridMat = nan(size(G,1), numel(P)); genRed = nan(1, numel(P));
    for k = 1:numel(P)
        b = Bt(Bt.W == w & Bt.participant == pids(k), :); if isempty(b) || ~isfinite(b.sim2), continue; end
        for g = 1:size(G,1) + 1
            if g <= size(G,1), th = G(g,:); else, th = generic; end
            r = J(J.W == w & J.k == k & all(abs(J.theta - th) < 1e-9, 2) & J.converged == 1, :);
            if isempty(r), continue; end
            [~, bI] = min(r.objTotal); red = 100*(1 - r.metCost(bI)/b.sim2);
            if g <= size(G,1), gridMat(g,k) = red; else, genRed(k) = red; end
            S = [S; table(w, pids(k), th, red, r.objTrackAngles(bI), r.ankleROM(bI), r.exoPosWork(bI), 'VariableNames', {'W','participant','theta','red','trackAngles','ankleROM','exoPosWork'})]; %#ok<AGROW>
        end
        [best, bi] = max(gridMat(:,k));
        lg('  %s: Sim2 %.4f | generic %.1f%% | best grid %.1f%% at peak %g rise %g\n', pids(k), b.sim2, genRed(k), best, G(bi,1), G(bi,2));
    end
    ok = all(isfinite(gridMat), 2); [gBest, gi] = max(mean(gridMat(ok,:), 2)); Gok = G(ok,:);
    pers = max(gridMat, [], 1); okIdx = find(ok); grp = gridMat(okIdx(gi), :);
    lg('  group best grid point: peak %g rise %g, mean %.1f%%; personal mean %.1f%%; benefit %.2f pp [%s]\n', ...
        Gok(gi,1), Gok(gi,2), gBest, mean(pers), mean(pers - grp), num2str(pers - grp, '%.2f '));
end
writetable(splitvars(S), fullfile(OUT,'grid_selected.csv'));
type(logf)
disp('TEST TRACKING DONE')

function logline(f, varargin)
fid = fopen(f, 'a'); fprintf(fid, varargin{:}); fclose(fid);
end
