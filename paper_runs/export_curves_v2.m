% Export per-participant curves for the v2 figures:
%  (1) controller torque-angle curves (default, group, personal; v2 Sim2 geometry,
%      torque saturation as in the simulations)
%  (2) simulated right-leg ankle angle, biological ankle moment (muscles + passive)
%      and exo torque over the full gait cycle for unpowered (Sim2), default,
%      group-optimised and personally optimised controllers
%  (3) measured ankle angle (mean, SD) of the unpowered trial (tracking data)
setenv('BIEXO_VARIANT','v2');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); assert(strcmp(cfg.variant,'v2'));
O = load(fullfile(cfg.paths.results,'optima.mat'));
out = fullfile(cfg.paths.results,'figdata'); P = cfg.participants;
C = table(); T = table(); M = table();
for i = 1:numel(P)
    id = P(i).id;
    S = load(fullfile(cfg.paths.results, id, 'sim2_unpowered')); r2 = S.result; clear S
    [sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
    td = TrackingData.loadStruct(fullfile(cfg.paths.data, P(i).unpowered));
    bw = td.participantMass; bh = td.participantHeight; pk = cfg.inner.peakTorqueFrac*bw;
    % (1) torque-angle curves
    th = struct('default', cfg.theta.default, 'group', O.thetaG, 'personal', O.thetaP(i,:));
    for c = fieldnames(th)'
        t = th.(c{1});
        mdl = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, pk, t(1:2), t(3:4), cfg.modelFile, bh, bw);
        mdl.satEps = cfg.inner.torqueSatEps;
        for ph = {'dorsi','plantar'}
            if strcmp(ph{1},'dorsi'), q = linspace(sa(1), ea(1), 101); st = [1;0];
            else, q = linspace(sa(2), ea(2), 101); st = [0;1]; end
            tau = arrayfun(@(x) -mdl.findExoMoment(x, st, [0;0], [0;0]), q);
            C = [C; table(repmat(string(id),101,1), repmat(string(c{1}),101,1), repmat(string(ph{1}),101,1), rad2deg(q(:)), tau(:), tau(:)/bw, ...
                'VariableNames', {'participant','controller','phase','angle_deg','torque_Nm','torque_Nmkg'})]; %#ok<AGROW>
        end
    end
    % (2) simulated trajectories
    files = {'unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
             'default',   fullfile(cfg.paths.results, id, ['res_' id '_default.mat']); ...
             'group',     fullfile(cfg.paths.results, id, ['res_cross_group_on_' id '.mat']); ...
             'personal',  fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat'])};
    for k = 1:size(files,1)
        if ~isfile(files{k,2}), fprintf('[%s] missing %s\n', id, files{k,1}); continue; end
        S = load(files{k,2}); r = S.result; clear S
        pr = r.problem; m = pr.model; N = pr.nNodes; X = r.X;
        Sx = X(pr.idx.states);
        iqr = find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r'));
        iql = find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l'));
        idof_r = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_r')); idof_l = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_l'));
        Mb = zeros(2,N);
        for n = 1:N, Mj = m.getJointmoments(Sx(:,n)); Mb(1,n) = Mj(idof_r); Mb(2,n) = Mj(idof_l); end
        ang = rad2deg([Sx(iqr,1:N), Sx(iql,1:N)]);
        mom = -[Mb(1,:), Mb(2,:)]/bw;                 % plantarflexion positive, Nm/kg
        if isa(pr, 'Collocation_Humotech')
            Me = pr.extractExoMomentPower(X); exo = -[Me(1,:), Me(2,:)]/bw;
        else, exo = zeros(1,2*N); end
        gc = (0:2*N-1)'/(2*N)*100;
        T = [T; table(repmat(string(id),2*N,1), repmat(string(files{k,1}),2*N,1), gc, ang(:), mom(:), exo(:), mom(:)+exo(:), ...
            'VariableNames', {'participant','condition','gc_pct','ankle_deg','bioMoment_Nmkg','exoTorque_Nmkg','totalMoment_Nmkg'})]; %#ok<AGROW>
    end
    % (3) measured unpowered ankle angle
    V = td.variables; k = strcmp(V.name,'ankle_angle_r'); mu = rad2deg(V.mean{k}); sd = rad2deg(V.var{k});   % v2 data: var column holds the SD
    gm = linspace(0,100,numel(mu))';
    M = [M; table(repmat(string(id),numel(mu),1), gm, mu(:), sd(:), 'VariableNames', {'participant','gc_pct','ankle_mean_deg','ankle_sd_deg'})]; %#ok<AGROW>
    fprintf('[%s] done\n', id);
end
writetable(C, fullfile(out,'controller_curves.csv'));
writetable(T, fullfile(out,'sim_trajectories.csv'));
writetable(M, fullfile(out,'measured_unpowered_ankle.csv'));
disp('CURVES DONE')
