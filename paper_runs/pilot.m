R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
P = cfg.participants(4);
t = tic; info = BiExoPaper.runBaselines(cfg, P); fprintf('baselines %.0f s\n', toc(t));
ctx = BiExoPaper.loadContext(cfg, P);
thetas = {cfg.theta.default, [0.997225 -0.455496 -0.379121 0.753246]};
tags = {'default','thesisDeployed'};
for k = 1:2
    o = BiExoPaper.solveController(cfg, ctx, thetas{k}, 'unpowered', tags{k}, fullfile(R,'results_paper','P4',['pilot_' tags{k}]));
    disp(o)
end
disp('PILOT DONE')
