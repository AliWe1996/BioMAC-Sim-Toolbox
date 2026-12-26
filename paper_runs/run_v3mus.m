% Driver: v3mus (see BiExoPaper.config, "v3 family"). Resumable; results in results_paper_v3mus.
% Launch: paper_runs/launch.sh run_v3mus      (set up 2026-11-02 — start only after Alex's go)
setenv('BIEXO_VARIANT', 'v3mus'); setenv('BIEXO_NOFIGS', '1');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); assert(strcmp(cfg.variant,'v3mus') && cfg.inner.peakTorqueFrac == 1.0);
if ~exist(cfg.paths.results,'dir'), mkdir(cfg.paths.results); end
if ~exist(fullfile(cfg.paths.results,'analysis'),'dir'), mkdir(fullfile(cfg.paths.results,'analysis')); end
RUNST = fullfile(R,'paper_runs','logs','run_v3mus_status.txt');
RUNSTAMP = @(msg) writelines(string(datetime('now')) + "  " + msg, RUNST, 'WriteMode', 'append');
RUNSTAMP("start v3mus");
RUNSTAGES = {'stage1_v3','stage2_design','stage3_refine','stage4_final','stage5_retry','analysis_v3','stage6_loo_group','export_figdata_v3'};
for RUNK = 1:numel(RUNSTAGES)
    try
        setenv('BIEXO_VARIANT', 'v3mus');
        run(fullfile(R,'paper_runs',[RUNSTAGES{RUNK} '.m']));
        RUNSTAMP(string(RUNSTAGES{RUNK}) + " complete");
    catch ME
        RUNSTAMP(string(RUNSTAGES{RUNK}) + " FAILED: " + ME.message);
    end
end
RUNSTAMP("ALL DONE");
