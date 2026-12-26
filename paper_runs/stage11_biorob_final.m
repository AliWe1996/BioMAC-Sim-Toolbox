% STAGE 11: validation of the FINAL inner loop on the BioRob 2024 cohort (Weiss et al. 2024),
% which has measured metabolic cost. Settings = v2/v3 inner loop: SD-normalised tracking,
% Wreg 1e-4, exo mass 0.7 + 0.7 kg per leg, smooth torque saturation (0.5 Nm), BioRob default
% controller (theta0 = [0 0 0.4 0], 0.75 Nm/kg, angles from each participant's Sim2).
%   Sim2 (unpowered, with mass) re-solved from the stage-9 Sim2 (pipeSD if available, else bioRob).
%   Default controller: two starts (Sim2 directly; torque continuation 0.25 -> 1 from Sim2);
%   the converged solution with the lowest inner objective J is kept.
% Output: results_paper_v2/biorob_cohort/<B>/sim2_final.mat, default_final.mat,
%         results_paper_v2/analysis/biorob_final.csv
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
setenv('BIEXO_VARIANT','v2'); cfg = BiExoPaper.config();
cfg.paths.data = fullfile(R,'data','BIOROB24');
resOld = fullfile(R,'results_paper','biorob_cohort');
resB = fullfile(cfg.paths.results,'biorob_cohort'); cfg.paths.tmp = fullfile(resB,'tmp'); if ~exist(cfg.paths.tmp,'dir'), mkdir(cfg.paths.tmp); end
ids = {'B1','B2','B4','B5','B6','B7','B8'};
meas = containers.Map(ids, {[5.10 4.32],[4.18 3.92],[4.84 3.96],[4.81 3.99],[4.64 4.02],[4.56 3.63],[3.90 3.88]});  % T1 baseline, T3 exo (W/kg), BioRob 2024
pool = BiExoPaper.startPool(cfg);
res = cell(numel(ids),1);
parfor k = 1:numel(ids)
    id = ids{k}; d = fullfile(resB, id); if ~exist(d,'dir'), mkdir(d); end
    r = struct('participant', string(id), 'sim2', NaN, 'default', NaN, 'red', NaN, 'start', "", 'msg', "");
    try
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, [id '_T1_sd.mat']));
        bw = td.participantMass; bh = td.participantHeight;
        dur = td.variables.mean{strcmp(td.variables.name,'dur')}; spd = td.extractData('speed','speed').variables.mean{1};
        % ---- Sim2
        f2 = fullfile(d, 'sim2_final');
        if ~isfile([f2 '.mat'])
            ig = '';
            cand = {"sens_" + id + "_sim2_pipeSD.mat", "sens_" + id + "_sim2_bioRob.mat", "sens_" + id + "_sim2_bioRob_retry.mat", "sens_" + id + "_sim2_bioRob_igB2.mat"};
            for ic = 1:numel(cand)
                if isfile(fullfile(resOld, id, cand{ic})), ig = fullfile(resOld, id, cand{ic}); break; end
            end
            S = load(ig); X0 = S.result.X; S = [];
            model = Gait2dc(cfg.modelFile, bh, bw); model.setExtraMass(cfg.inner.exoMassRows);
            pr = BiExoPaper.buildProblem(cfg, model, td, spd, dur, X0, f2, 0); model.setExtraMass(cfg.inner.exoMassRows);
            sol = IPOPT(); sol.setOptionField('max_iter', 10000); sol.setOptionField('print_level', 0);
            rs = sol.solve(pr);
            if ~any(rs.info.status == [0 1]), error('Sim2 status %d', rs.info.status); end
            rs.save(f2);
        end
        S = load(f2); r2 = S.result; S = [];
        c2 = real(r2.problem.getMetabolicCost(r2.X)); r.sim2 = c2;
        [sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
        ctx = struct('id', id, 'num', k, 'bodyMass', bw, 'bodyHeight', bh, 'targetDuration', dur, 'targetSpeed', spd, ...
            'startAngle', sa, 'endAngle', ea, 'maxDF', sa(2) + 5*pi/180, 'X0', r2.X, 'musSD', [], 'files', struct('unpowered', [id '_T1_sd.mat']));
        % ---- default controller, two starts
        best = []; bestJ = inf; bestStart = "";
        [o, ~] = BiExoPaper.solveController(cfg, ctx, cfg.theta.default, 'unpowered', [id '_def_direct'], fullfile(d, 'default_direct'));
        if o.converged && o.objTotal < bestJ, best = o; bestJ = o.objTotal; bestStart = "direct"; end
        c = ctx; ok = true;
        for sc = [0.25 0.5 0.75 1]
            cc = cfg; cc.inner.peakTorqueFrac = sc*cfg.inner.peakTorqueFrac; sf = ''; if sc == 1, sf = fullfile(d, 'default_cont'); end
            [o2, Xs] = BiExoPaper.solveController(cc, c, cfg.theta.default, 'unpowered', [id '_def_cont'], sf);
            if ~o2.converged, ok = false; break; end
            c.X0 = Xs;
        end
        if ok && o2.objTotal < bestJ, best = o2; bestJ = o2.objTotal; bestStart = "continuation"; end
        if ~isempty(best), r.default = best.metCost; r.red = 100*(c2 - best.metCost)/c2; r.start = bestStart; end
    catch ME
        r.msg = string(ME.message);
    end
    res{k} = r;
end
T = struct2table([res{:}]');
T.measured = nan(height(T),1); for k = 1:numel(ids), v = meas(ids{k}); T.measured(k) = 100*(v(1) - v(2))/v(1); end
writetable(T, fullfile(cfg.paths.results,'analysis','biorob_final.csv'));
disp(T)
ok = isfinite(T.red);
fprintf('Final inner loop, BioRob cohort: simulated %.1f +/- %.1f %% (n = %d), measured %.1f +/- %.1f %% (same participants), all measured %.1f +/- %.1f %%\n', ...
    mean(T.red(ok)), std(T.red(ok)), sum(ok), mean(T.measured(ok)), std(T.measured(ok)), mean(T.measured), std(T.measured));
if sum(ok) > 2, fprintf('r(sim, measured) = %.2f\n', corr(T.red(ok), T.measured(ok))); end
disp('STAGE11 DONE')
