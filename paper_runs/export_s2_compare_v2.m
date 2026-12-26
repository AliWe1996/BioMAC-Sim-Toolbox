% Session-2 comparison (v2): measured gait with the thesis-optimised (deployed)
% controller vs simulations. Exports right-leg hip/knee/ankle angles, GRF x/y,
% biological ankle moment and exo torque over the full gait cycle (100 samples).
%  measured : unpowered trial (Session 1) and optimised trial (Session 2), mean and SD
%  simulated: unpowered (Sim2), personal optimum (predicted), deployed controller
%             predicted (Sim4a, tracks unpowered gait), deployed tracking Session 2 (Sim4b)
setenv('BIEXO_VARIANT','v2');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); P = cfg.participants;
TO = BiExoPaper.thesisOptima(cfg);
out = fullfile(cfg.paths.results,'figdata');
qn = {'hip_flexion','knee_angle','ankle_angle'};
Tm = table(); Ts = table();
g100 = linspace(0,100,101)'; g100 = g100(1:100);
for i = 1:numel(P)
    id = P(i).id;
    % ---- measured
    for c = {'unpowered','optimised'}
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, P(i).(c{1})));
        V = td.variables;
        for v = [strcat(qn, '_r'), {'GRF_x_r','GRF_y_r'}]
            k = strcmp(V.name, v{1}); mu = V.mean{k}; sd = V.var{k};        % v2 data: var = SD
            if startsWith(v{1},'GRF'), f = 1; else, f = 180/pi; end
            x = linspace(0,100,numel(mu))';
            Tm = [Tm; table(repmat(string(id),100,1), repmat(string(c{1}),100,1), repmat(string(v{1}),100,1), g100, ...
                f*interp1(x, mu, g100), f*interp1(x, sd, g100), 'VariableNames', {'participant','condition','variable','gc_pct','mean','sd'})]; %#ok<AGROW>
        end
    end
    % ---- simulated
    dep = TO(TO.owner == string(id) & TO.deployed, :);
    files = {'sim_unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
             'sim_personal',  fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat']); ...
             'sim_deployed_pred', fullfile(cfg.paths.results, id, sprintf('res_%s_thesis_%s_s%d.mat', id, id, dep.seed)); ...
             'sim_deployed_S2',   fullfile(cfg.paths.results, id, ['res_' id '_deployed_trackOptimised.mat'])};
    for k = 1:size(files,1)
        if ~isfile(files{k,2}), fprintf('[%s] missing %s\n', id, files{k,1}); continue; end
        S = load(files{k,2}); r = S.result; clear S
        pr = r.problem; m = pr.model; N = pr.nNodes; X = r.X; Sx = X(pr.idx.states);
        bw = m.bodymass;
        nm = string(m.states.name); ty = string(m.states.type);
        vals = struct();
        for q = qn
            ir = find(ty=="q" & nm==q{1}+"_r"); il = find(ty=="q" & nm==q{1}+"_l");
            vals.(q{1}+"_r") = rad2deg([Sx(ir,1:N), Sx(il,1:N)]);
        end
        for ax = ["x","y"]
            ir = find(ty=="F"+ax & contains(nm,"_r")); il = find(ty=="F"+ax & contains(nm,"_l"));
            vals.("GRF_"+ax+"_r") = [sum(Sx(ir,1:N),1), sum(Sx(il,1:N),1)];
        end
        idr = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_r')); idl = find(strcmp(m.dofs.Properties.RowNames,'ankle_angle_l'));
        Mb = zeros(2,N); for n = 1:N, Mj = m.getJointmoments(Sx(:,n)); Mb(:,n) = [Mj(idr); Mj(idl)]; end
        vals.bioAnkleMoment = -[Mb(1,:), Mb(2,:)]/bw;
        if isa(pr,'Collocation_Humotech'), Me = pr.extractExoMomentPower(X); vals.exoTorque = -[Me(1,:), Me(2,:)]/bw; else, vals.exoTorque = zeros(1,2*N); end
        for f = fieldnames(vals)'
            Ts = [Ts; table(repmat(string(id),2*N,1), repmat(string(files{k,1}),2*N,1), repmat(string(f{1}),2*N,1), (0:2*N-1)'/(2*N)*100, vals.(f{1})(:), ...
                'VariableNames', {'participant','condition','variable','gc_pct','value'})]; %#ok<AGROW>
        end
    end
    fprintf('[%s] done\n', id);
end
writetable(Tm, fullfile(out,'s2_measured.csv'));
writetable(Ts, fullfile(out,'s2_simulated.csv'));
disp('S2 DONE')
