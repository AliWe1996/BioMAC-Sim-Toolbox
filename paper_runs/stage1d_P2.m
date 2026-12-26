% P2: rebuild baseline chain (Sim1 from thesis Sim1), then Sim3 (all continuation
% strategies); if Sim3 still fails, build the predicted-default initial guess.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
P = cfg.participants(2);
try
    info = BiExoPaper.runBaselines(cfg, P); disp(info);
catch ME
    disp(ME.message);
end
if ~isfile(fullfile(cfg.paths.results, 'P2', 'sim3_powered_default.mat'))
    setenv('BASE_P', '2');
    run(fullfile(R,'paper_runs','stage1c_ig.m'));
end
disp('STAGE1C P2 FINISHED')
