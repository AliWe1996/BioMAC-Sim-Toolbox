% Re-solve the two v3 controllers whose saved solutions used the buggy extrapolation
% (P1 personal optimum, P6 default) with the fixed Gait2dc_HumoAnkle. Results -> jobs/extrapfix.
setenv('BIEXO_VARIANT','v3');
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); O = load(fullfile(cfg.paths.results,'optima.mat'));
od = fullfile(cfg.paths.results,'jobs','extrapfix'); if ~exist(od,'dir'), mkdir(od); end
P = cfg.participants;
jobs = {1, 'P1_personal', O.thetaP(1,:); 6, 'P6_default', []};
for k = 1:size(jobs,1)
    ctx = BiExoPaper.loadContext(cfg, P(jobs{k,1}));
    th = jobs{k,3}; if isempty(th), th = BiExoPaper.defaultTheta(cfg, ctx); end
    out = BiExoPaper.solveController(cfg, ctx, th, 'unpowered', jobs{k,2}, fullfile(od, ['res_' jobs{k,2}]));
    out.jobId = string(jobs{k,2}); save(fullfile(od, [jobs{k,2} '.mat']), 'out');
    fprintf('%s: %s  red %.2f %%  (metCost %.4f, Sim2 %.4f)\n', jobs{k,2}, out.failMode, 100*(ctx.costSim2-out.metCost)/ctx.costSim2, out.metCost, ctx.costSim2);
end
disp('RESOLVE DONE')
