% Export figure data for v3 (timing optimisation at 1 Nm/kg) to results_paper_v3/figdata:
%  controller_curves.csv  torque-angle curves (default, group, personal; both phases)
%  sim_trajectories.csv   ankle angle, biological moment, exo torque over the gait cycle
%  measured_unpowered_ankle.csv
%  evals.csv              all converged unpowered evaluations (theta, reduction)
%  gp_timing_grid.csv     GP mean over (onsetGap, peakShift) at the participant's GP-optimal concavities
%  gp_conc_grid.csv       GP mean over (concDorsi, concPlantar) at the GP-optimal timing
if isempty(getenv('BIEXO_VARIANT')), setenv('BIEXO_VARIANT','v3'); end
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); assert(startsWith(cfg.variant,'v3'));
O = load(fullfile(cfg.paths.results,'optima.mat'));
S = load(fullfile(cfg.paths.results,'all_unpowered_evals.mat')); A = S.A;
out = fullfile(cfg.paths.results,'figdata'); if ~exist(out,'dir'), mkdir(out); end
P = cfg.participants; ids = string({P.id});
C = table(); T = table(); M = table(); E = table(); G1 = table(); G2 = table();
lb = cfg.theta.lb; ub = cfg.theta.ub;
for i = 1:numel(P)
    id = P(i).id;
    evalc('ctx = BiExoPaper.loadContext(cfg, P(i));');
    bw = ctx.bodyMass; pk = cfg.inner.peakTorqueFrac*bw;
    th = struct('default', BiExoPaper.defaultTheta(cfg, ctx), 'group', O.thetaG, 'personal', O.thetaP(i,:));
    qlo = ctx.endAngle(2) - 3*pi/180; qhi = ctx.maxDF + 3*pi/180; q = linspace(qlo, qhi, 161);
    for c = fieldnames(th)'
        [sa, ea, sk, cc] = BiExoPaper.controllerGeometry(cfg, ctx, th.(c{1}));
        evalc('mdl = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, pk, sk, cc, cfg.modelFile, ctx.bodyHeight, bw);');
        mdl.satEps = cfg.inner.torqueSatEps;
        for ph = {'dorsi','plantar'}
            st = [1;0]; if strcmp(ph{1},'plantar'), st = [0;1]; end
            tau = arrayfun(@(x) -mdl.findExoMoment(x, st, [0;0], [0;0]), q);
            n = numel(q);
            C = [C; table(repmat(string(id),n,1), repmat(string(c{1}),n,1), repmat(string(ph{1}),n,1), rad2deg(q(:)), tau(:)/bw, ...
                repmat(rad2deg(sa(1)),n,1), repmat(rad2deg(sa(2)),n,1), repmat(rad2deg(ea(2)),n,1), ...
                'VariableNames', {'participant','controller','phase','angle_deg','torque_Nmkg','onset_deg','peak_deg','offset_deg'})]; %#ok<AGROW>
        end
    end
    files = {'unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
             'default',   fullfile(cfg.paths.results, id, ['res_' id '_default.mat']); ...
             'group',     fullfile(cfg.paths.results, id, ['res_cross_group_on_' id '.mat']); ...
             'personal',  fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat'])};
    for k = 1:size(files,1)
        if ~isfile(files{k,2}), fprintf('[%s] missing %s\n', id, files{k,1}); continue; end
        evalc('S = load(files{k,2}); r = S.result;'); clear S
        pr = r.problem; m = pr.model; N = pr.nNodes; X = r.X; Sx = X(pr.idx.states);
        iqr = find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r'));
        iql = find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l'));
        idof_r = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_r')); idof_l = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_l'));
        Mb = zeros(2,N);
        for n = 1:N, Mj = m.getJointmoments(Sx(:,n)); Mb(1,n) = Mj(idof_r); Mb(2,n) = Mj(idof_l); end
        ang = rad2deg([Sx(iqr,1:N), Sx(iql,1:N)]); mom = -[Mb(1,:), Mb(2,:)]/bw;
        if isa(pr, 'Collocation_Humotech'), Me = pr.extractExoMomentPower(X); exo = -[Me(1,:), Me(2,:)]/bw; else, exo = zeros(1,2*N); end
        gc = (0:2*N-1)'/(2*N)*100;
        T = [T; table(repmat(string(id),2*N,1), repmat(string(files{k,1}),2*N,1), gc, ang(:), mom(:), exo(:), ...
            'VariableNames', {'participant','condition','gc_pct','ankle_deg','bioMoment_Nmkg','exoTorque_Nmkg'})]; %#ok<AGROW>
    end
    td = TrackingData.loadStruct(fullfile(cfg.paths.data, P(i).unpowered));
    V = td.variables; k = strcmp(V.name,'ankle_angle_r'); mu = rad2deg(V.mean{k}); sd = rad2deg(V.var{k});
    gm = linspace(0,100,numel(mu))';
    M = [M; table(repmat(string(id),numel(mu),1), gm, mu(:), sd(:), 'VariableNames', {'participant','gc_pct','ankle_mean_deg','ankle_sd_deg'})]; %#ok<AGROW>
    % evaluations + GP grids
    Ai = A(A.participant == string(id) & A.converged == 1, :);
    red = 100*(ctx.costSim2 - Ai.metCost)/ctx.costSim2;
    E = [E; [table(repmat(string(id),height(Ai),1), Ai.jobId, red, 'VariableNames', {'participant','jobId','red_pct'}), ...
        array2table(Ai.theta, 'VariableNames', cfg.theta.names)]]; %#ok<AGROW>
    inb = all(Ai.theta >= lb & Ai.theta <= ub, 2);
    gp = fitrgp(Ai.theta(inb,:), red(inb), 'KernelFunction','ardmatern52', 'Standardize', true);
    nd = numel(lb); rng(3); As = lb + rand(50000,nd).*(ub-lb); [~, b] = max(predict(gp, As)); tb = As(b,:);
    if nd == 4, d1 = [3 4]; d2 = [1 2]; else, d1 = [1 2]; d2 = [1 3]; end   % time-based (3-D): peak x rise, peak x fall
    nm = cfg.theta.names;
    g1 = linspace(lb(d1(1)), ub(d1(1)), 46); g2 = linspace(lb(d1(2)), ub(d1(2)), 41); [X1, X2] = meshgrid(g1, g2);
    Xq = repmat(tb, numel(X1), 1); Xq(:,d1(1)) = X1(:); Xq(:,d1(2)) = X2(:);
    G1 = [G1; table(repmat(string(id),numel(X1),1), X1(:), X2(:), predict(gp, Xq), 'VariableNames', [{'participant'}, nm(d1), {'gpRed'}])]; %#ok<AGROW>
    h1 = linspace(lb(d2(1)), ub(d2(1)), 41); h2 = linspace(lb(d2(2)), ub(d2(2)), 41); [Y1, Y2] = meshgrid(h1, h2);
    Xq = repmat(tb, numel(Y1), 1); Xq(:,d2(1)) = Y1(:); Xq(:,d2(2)) = Y2(:);
    G2 = [G2; table(repmat(string(id),numel(Y1),1), Y1(:), Y2(:), predict(gp, Xq), 'VariableNames', [{'participant'}, nm(d2), {'gpRed'}])]; %#ok<AGROW>
    fprintf('[%s] done\n', id);
end
writetable(C, fullfile(out,'controller_curves.csv'));
writetable(T, fullfile(out,'sim_trajectories.csv'));
writetable(M, fullfile(out,'measured_unpowered_ankle.csv'));
writetable(E, fullfile(out,'evals.csv'));
writetable(G1, fullfile(out,'gp_timing_grid.csv'));
writetable(G2, fullfile(out,'gp_conc_grid.csv'));
disp('FIGDATA v3 DONE')
