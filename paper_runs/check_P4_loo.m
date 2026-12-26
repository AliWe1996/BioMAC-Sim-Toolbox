% Is P4's poor leave-one-out result a local optimum of the inner problem?
% Re-solve the LOO group controller for P4 from (a) P4's personal-optimum solution and
% (b) the in-sample group solution; compare with the stage-6 solve (from the 1 Nm/kg IG).
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
for v = ["v3fix","v3mus"]
    setenv('BIEXO_VARIANT', v); cfg = BiExoPaper.config();
    P = cfg.participants(4); ctx = BiExoPaper.loadContext(cfg, P);
    L = readtable(fullfile(cfg.paths.results,'analysis','loo_group_bo.csv'),'TextType','string');
    th = [L.thetaLOO_1(4) L.thetaLOO_2(4) L.thetaLOO_3(4) L.thetaLOO_4(4)];
    S0 = load(fullfile(cfg.paths.results,'jobs','loo','hold_P4','heldout_P4.mat')); o0 = S0.out;
    starts = {'personal', fullfile(cfg.paths.results,'P4','res_cross_optP4_on_P4.mat'); 'group', fullfile(cfg.paths.results,'P4','res_cross_group_on_P4.mat')};
    red = @(c) 100*(ctx.costSim2 - c)/ctx.costSim2;
    fprintf('[%s] stage-6 solve (IG): %.2f %%  J: track %.4f effort %.4f\n', v, red(o0.metCost), o0.objTrackAngles + o0.objTrackGRF, o0.objEffort);
    for k = 1:size(starts,1)
        S = load(starts{k,2}); c = ctx; c.X0 = S.result.X; clear S
        o = BiExoPaper.solveController(cfg, c, th, 'unpowered', "P4loo_from_" + starts{k,1}, '');
        fprintf('[%s] from %-8s: %s %.2f %%  J: track %.4f effort %.4f  tOn %g tPk %g posW %.1f netW %.1f maxDF %.1f\n', v, starts{k,1}, o.failMode, red(o.metCost), ...
            o.objTrackAngles + o.objTrackGRF, o.objEffort, o.tOnsetExoTorque, o.tPeakExoTorque, o.exoPosWork, o.exoNetWork, o.peakDorsiflexion);
    end
end
disp('P4 CHECK DONE')
