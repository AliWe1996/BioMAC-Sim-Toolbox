% STAGE 1: corrected baselines (Sim1, Sim2, Sim3) for all participants, in parallel.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
BiExoPaper.startPool(cfg);
P = cfg.participants;
infos = cell(numel(P),1);
parfor k = 1:numel(P)
    try
        infos{k} = BiExoPaper.runBaselines(cfg, P(k));
    catch ME
        infos{k} = struct('id', P(k).id, 'error', ME.message);
    end
end
for k = 1:numel(P), disp(infos{k}); end
save(fullfile(cfg.paths.results, 'stage1_baselines.mat'), 'infos');
disp('STAGE1 DONE')
