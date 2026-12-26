% Sim4b (v2: hardware-deployed controller, 0.75 Nm/kg, tracking the measured Session-2 trial)
% vs the v3fix personal optimum (1 Nm/kg, predicted from the unpowered trial) vs unpowered (Sim2).
% Also the measured ankle angle of the unpowered and of the Session-2 optimised trial.
% -> results_paper_v3fix/figdata/sim4b_vs_v3.csv, sim4b_vs_v3_measured.csv, sim4b_vs_v3_costs.csv
% VARIANT 'sim4a': Sim4a of the thesis (results_final) and Sim4a re-solved in v2 instead of the v3 personal optimum
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
setenv('BIEXO_VARIANT','v3fix'); cfg = BiExoPaper.config(); P = cfg.participants;
setenv('BIEXO_VARIANT','v2'); cfg2 = BiExoPaper.config(); setenv('BIEXO_VARIANT','v3fix');
T = table(); M = table(); K = table();
for i = 1:numel(P)
    id = P(i).id;
    files = {'unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
             'sim4b',     fullfile(cfg2.paths.results, id, ['res_' id '_deployed_trackOptimised.mat']); ...
             'sim4a_v2',  fullfile(cfg2.paths.results, id, sprintf('res_%s_thesis_%s_s%d.mat', id, id, P(i).deployedSeed)); ...
             'sim4a_thesis', fullfile(cfg.paths.thesis, sprintf('Par%d', P(i).num), 'sim4a_bilevel_optimised.mat'); ...
             'sim2_thesis',  fullfile(cfg.paths.thesis, sprintf('Par%d', P(i).num), 'sim2_unpowered_walking.mat')};
    if ~isfile(files{4,2}), files{4,2} = fullfile(cfg.paths.thesis, sprintf('Par%d', P(i).num), 'sim4a_bilevel optimised.mat'); end   % P1: space in thesis file name
    c2 = NaN;
    for k = 1:size(files,1)
        evalc('S = load(files{k,2}); fn = fieldnames(S); r = S.(fn{1});'); clear S
        pr = r.problem; m = pr.model; N = pr.nNodes; X = r.X; Sx = X(pr.idx.states); bw = m.bodymass;
        iqr = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r'); iql = strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l');
        idr = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_r')); idl = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_l'));
        Mb = zeros(2,N); for n = 1:N, Mj = m.getJointmoments(Sx(:,n)); Mb(:,n) = Mj([idr idl]); end
        ang = rad2deg([Sx(iqr,1:N), Sx(iql,1:N)]); mom = -[Mb(1,:), Mb(2,:)]/bw;
        if isa(pr,'Collocation_Humotech'), Me = pr.extractExoMomentPower(X); exo = -[Me(1,:), Me(2,:)]/bw; else, exo = zeros(1,2*N); end
        isA = strcmp(m.states.type,'a'); nm = string(m.states.name);
        act = @(mu) [Sx(isA & nm == mu + "_r",1:N), Sx(isA & nm == mu + "_l",1:N)];
        sol = act("Soleus"); gas = act("Gastroc");
        gc = (0:2*N-1)'/(2*N)*100;
        T = [T; table(repmat(string(id),2*N,1), repmat(string(files{k,1}),2*N,1), gc, ang(:), mom(:), exo(:), mom(:)+exo(:), sol(:), gas(:), ...
            'VariableNames', {'participant','condition','gc_pct','ankle_deg','bioMoment_Nmkg','exoTorque_Nmkg','totalMoment_Nmkg','soleus','gastroc'})]; %#ok<AGROW>
        mc = real(pr.getMetabolicCost(X)); if k == 1, c2 = mc; end
        cref = c2; if strcmp(files{k,1}, 'sim4a_thesis'), St = load(files{5,2}); fs = fieldnames(St); rs = St.(fs{1}); cref = real(rs.problem.getMetabolicCost(rs.X)); clear St; end
        K = [K; table(string(id), string(files{k,1}), mc, 100*(cref - mc)/cref, max(exo), 'VariableNames', {'participant','condition','metCost','red_vs_sim2_pct','peakExo_Nmkg'})]; %#ok<AGROW>
    end
    for tr = {}
        fname = P(i).unpowered; if strcmp(tr{1},'optimised'), fname = P(i).optimised; end
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, fname)); V = td.variables; k = strcmp(V.name,'ankle_angle_r');
        mu = rad2deg(V.mean{k}); sd = rad2deg(V.var{k}); g = linspace(0,100,numel(mu))';
        M = [M; table(repmat(string(id),numel(mu),1), repmat(string(tr{1}),numel(mu),1), g, mu(:), sd(:), ...
            'VariableNames', {'participant','trial','gc_pct','ankle_mean_deg','ankle_sd_deg'})]; %#ok<AGROW>
    end
    fprintf('[%s] done\n', id);
end
out = fullfile(cfg.paths.results,'figdata');
writetable(T, fullfile(out,'sim4a_vs_4b.csv')); writetable(K, fullfile(out,'sim4a_vs_4b_costs.csv'));
disp(K); disp('SIM4A EXPORT DONE')
