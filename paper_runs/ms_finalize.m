% Final (multi-start) solutions and figure data for a v3-family run (BIEXO_VARIANT).
%   For default, group, LOO group and the participant's own (re-selected) personal optimum, the
%   multi-start-selected solution (stage 7: best start by inner objective) is re-solved from that
%   start and saved as <P>/ms_<ctrl>.mat. Then writes, in the formats used by the figure scripts:
%     analysis_ms/controllers_default_personal_group.csv, cross_matrix_reduction_pct.csv, v2_vs_v3.csv,
%                 landscape_sensitivity.csv (copied)
%     figdata_ms/ controller_curves.csv, sim_trajectories.csv, measured_unpowered_ankle.csv,
%                 activations.csv, gp_timing_grid.csv / gp_conc_grid.csv / evals.csv (copied)
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant,'v3'));
cfg.participants = cfg.participants(BiExoPaper.available(cfg));
P = cfg.participants; nP = numel(P); ids = string({P.id});
for k = 1:nP, ctxs(k) = BiExoPaper.loadContext(cfg, P(k)); end %#ok<SAGROW>
MS = load(fullfile(cfg.paths.results,'ms_optima.mat')); Sel = MS.SelB;
AN = fullfile(cfg.paths.results,'analysis_ms'); FD = fullfile(cfg.paths.results,'figdata_ms');
if ~exist(AN,'dir'), mkdir(AN); end, if ~exist(FD,'dir'), mkdir(FD); end
startFile = @(i, s) {[], fullfile(cfg.paths.results, P(i).id, ['res_cross_opt' P(i).id '_on_' P(i).id '.mat']), ...
                     fullfile(cfg.paths.results, P(i).id, ['res_cross_group_on_' P(i).id '.mat'])};
ctrls = ["default","group","looGroup","personal"]; if cfg.reduced, ctrls(ctrls == "looGroup") = []; end
jobs = struct('i',{},'ctrl',{},'sel',{},'theta',{},'start',{});
for i = 1:nP
    for c = ctrls
        key = c; if c == "personal", key = "opt" + ids(i); end
        r = Sel(Sel.pIdx == i & Sel.ctrl == key, :);
        jobs(end+1) = struct('i', i, 'ctrl', c, 'sel', key, 'theta', r.theta(1,:), 'start', r.bestStart(1)); %#ok<SAGROW>
    end
end
X0 = cell(nP,3);
for i = 1:nP
    f = startFile(i); X0{i,1} = ctxs(i).X0;
    S = load(f{2}); X0{i,2} = S.result.X; S = load(f{3}); X0{i,3} = S.result.X;
end
clear S
pool = BiExoPaper.startPool(cfg); opts = parforOptions(pool, 'RangePartitionMethod', 'fixed', 'SubrangeSize', 1);
outs = cell(numel(jobs),1);
parfor (k = 1:numel(jobs), opts)
    j = jobs(k); c = ctxs(j.i); c.X0 = X0{j.i, j.start};
    f = fullfile(cfg.paths.results, P(j.i).id, "ms_" + j.ctrl);
    o = BiExoPaper.solveController(cfg, c, j.theta, 'unpowered', char("ms_" + j.ctrl), char(f));
    outs{k} = o;
end
% controllers table (same format as analysis_v3)
rows = table(); c2 = real([ctxs.costSim2]);
for k = 1:numel(jobs)
    j = jobs(k); o = outs{k}; i = j.i;
    [sa, ea] = BiExoPaper.controllerGeometry(cfg, ctxs(i), j.theta);
    row = table(ids(i), j.ctrl, o.converged, 100*(c2(i) - o.metCost)/c2(i), 'VariableNames', {'participant','controller','converged','red_pct'});
    row = [row, array2table(j.theta, 'VariableNames', cfg.theta.names)]; %#ok<AGROW>
    row.onsetAngle_deg = sa(1)*180/pi; row.peakAngle_deg = sa(2)*180/pi; row.offsetAngle_deg = ea(2)*180/pi; row.maxDF_sim2_deg = ctxs(i).maxDF*180/pi;
    for m = {'metCost','peakExoTorque','tOnsetExoTorque','tPeakExoTorque','tOffsetExoTorque','exoPosWork','exoNetWork','ankleROM','peakDorsiflexion','objTotal'}, row.(m{1}) = o.(m{1}); end
    row.msStart = j.start; row.msSelectedCost = Sel.metCost(Sel.pIdx == i & Sel.ctrl == j.sel);
    rows = [rows; row]; %#ok<AGROW>
end
rows.peakExoTorque_Nmkg = rows.peakExoTorque ./ arrayfun(@(p) ctxs(ids == p).bodyMass, rows.participant);
writetable(rows, fullfile(AN,'controllers_default_personal_group.csv'));
fprintf('max |re-solve - selected| metCost: %.2e\n', max(abs(rows.metCost - rows.msSelectedCost)));
% cross matrix (rows evaluated on, cols owner) from the multi-start selection
M = nan(nP); for i = 1:nP, for j = 1:nP, if cfg.reduced && i ~= j, continue; end, r = Sel(Sel.pIdx == i & Sel.ctrl == "opt" + ids(j), :); M(i,j) = 100*(c2(i) - r.metCost)/c2(i); end, end
writematrix(M, fullfile(AN,'cross_matrix_reduction_pct.csv'));
% v2 vs v3 (v2 raw values as before, v3 = multi-start)
H2 = readtable(fullfile(R,'results_paper_v2','analysis','H1_personal_vs_group.csv'),'TextType','string'); [~, jj] = ismember(ids, H2.participant);
q = @(c) arrayfun(@(p) rows.red_pct(rows.participant == p & rows.controller == c), ids);
writetable(table(ids', H2.red_default(jj), q("default")', H2.red_groupOpt(jj), q("group")', H2.red_ownOpt(jj), q("personal")', ...
    'VariableNames', {'participant','v2_default','v3_default','v2_group','v3_group','v2_personal','v3_personal'}), fullfile(AN,'v2_vs_v3.csv'));
copyfile(fullfile(cfg.paths.results,'analysis','landscape_sensitivity.csv'), AN);
for f = {'gp_timing_grid.csv','gp_conc_grid.csv','evals.csv','measured_unpowered_ankle.csv'}, copyfile(fullfile(cfg.paths.results,'figdata',f{1}), FD); end
% curves, trajectories, activations
C = table(); T = table(); Aa = table();
for i = 1:nP
    id = P(i).id; ctx = ctxs(i); bw = ctx.bodyMass; pk = cfg.inner.peakTorqueFrac*bw;
    qlo = ctx.endAngle(2) - 3*pi/180; qhi = ctx.maxDF + 3*pi/180; qq = linspace(qlo, qhi, 161);
    for c = ["default","group","personal"]
        th = rows{rows.participant == ids(i) & rows.controller == c, cfg.theta.names};
        [sa, ea, sk, cc] = BiExoPaper.controllerGeometry(cfg, ctx, th);
        evalc('mdl = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, pk, sk, cc, cfg.modelFile, ctx.bodyHeight, bw);'); mdl.satEps = cfg.inner.torqueSatEps;
        for ph = {'dorsi','plantar'}
            st = [1;0]; if strcmp(ph{1},'plantar'), st = [0;1]; end
            tau = arrayfun(@(x) -mdl.findExoMoment(x, st, [0;0], [0;0]), qq); n = numel(qq);
            C = [C; table(repmat(string(id),n,1), repmat(c,n,1), repmat(string(ph{1}),n,1), rad2deg(qq(:)), tau(:)/bw, repmat(rad2deg(sa(1)),n,1), repmat(rad2deg(sa(2)),n,1), repmat(rad2deg(ea(2)),n,1), ...
                'VariableNames', {'participant','controller','phase','angle_deg','torque_Nmkg','onset_deg','peak_deg','offset_deg'})]; %#ok<AGROW>
        end
    end
    files = {"unpowered", fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); "default", fullfile(cfg.paths.results, id, 'ms_default.mat'); ...
             "group", fullfile(cfg.paths.results, id, 'ms_group.mat'); "personal", fullfile(cfg.paths.results, id, 'ms_personal.mat')};
    for k = 1:size(files,1)
        if ~isfile(files{k,2}), fprintf('[%s] missing %s\n', id, files{k,1}); continue; end
        evalc('S = load(files{k,2}); r = S.result;'); clear S
        pr = r.problem; m = pr.model; N = pr.nNodes; X = r.X; Sx = X(pr.idx.states);
        iqr = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r'); iql = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l');
        idr = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_r')); idl = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_l'));
        Mb = zeros(2,N); for n = 1:N, Mj = m.getJointmoments(Sx(:,n)); Mb(:,n) = Mj([idr idl]); end
        ang = rad2deg([Sx(iqr,1:N), Sx(iql,1:N)]); mom = -[Mb(1,:), Mb(2,:)]/bw;
        if isa(pr,'Collocation_Humotech'), Me = pr.extractExoMomentPower(X); exo = -[Me(1,:), Me(2,:)]/bw; else, exo = zeros(1,2*N); end
        gc = (0:2*N-1)'/(2*N)*100;
        T = [T; table(repmat(string(id),2*N,1), repmat(files{k,1},2*N,1), gc, ang(:), mom(:), exo(:), ...
            'VariableNames', {'participant','condition','gc_pct','ankle_deg','bioMoment_Nmkg','exoTorque_Nmkg'})]; %#ok<AGROW>
        nm = string(m.states.name); isA = strcmp(m.states.type,'a'); mus = erase(nm(isA & endsWith(nm,"_r")), "_r");
        for jm = 1:numel(mus)
            a = [Sx(isA & nm == mus(jm) + "_r",1:N), Sx(isA & nm == mus(jm) + "_l",1:N)]';
            Aa = [Aa; table(repmat(string(id),2*N,1), repmat(files{k,1},2*N,1), repmat(mus(jm),2*N,1), gc, a, ...
                'VariableNames', {'participant','condition','muscle','gc_pct','activation'})]; %#ok<AGROW>
        end
    end
    fprintf('[%s] figdata done\n', id);
end
writetable(C, fullfile(FD,'controller_curves.csv')); writetable(T, fullfile(FD,'sim_trajectories.csv')); writetable(Aa, fullfile(FD,'activations.csv'));
disp('MS FINALIZE DONE')
