% Re-run baselines for one participant (env BASE_P) starting at continuation attempt 2
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
k = str2double(getenv('BASE_P'));
P = cfg.participants(k); P.sim3Start = 2;
info = BiExoPaper.runBaselines(cfg, P);
disp(info); disp('STAGE1B DONE')
