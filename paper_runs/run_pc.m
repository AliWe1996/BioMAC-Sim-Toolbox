% Driver: Poggensee & Collins comparison (agreed 2026-11-17). Full pipeline per variant:
%   stage1 (baselines + IG) -> design -> personal/group BO -> cross-evaluation -> retries ->
%   analysis -> leave-one-out group -> figure data -> multi-start (stage 7) -> ms_finalize.
% Variants from env BIEXO_RUNLIST (comma-separated), default all four. BIEXO_TEST=1: smoke test.
% Status per variant: paper_runs/logs/run_pc_<variant>.txt. Resumable (stages skip finished jobs).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R)); rmpath(genpath(fullfile(R,'paper_runs','logs')));
RUNLIST = getenv('BIEXO_RUNLIST'); if isempty(RUNLIST), RUNLIST = 'v3tb054,v3ab054,v3tb065,v3ab065'; end
RUNLIST = strsplit(RUNLIST, ',');
RUNSTAGES = {'stage1_v3','stage2_design','stage3_refine','stage4_final','stage5_retry','analysis_v3', ...
             'stage6_loo_group','export_figdata_v3','stage7_multistart','ms_finalize'};
for RUNV = 1:numel(RUNLIST)
    setenv('BIEXO_VARIANT', RUNLIST{RUNV}); setenv('BIEXO_NOFIGS', '1');
    RUNCFG = BiExoPaper.config();
    if ~exist(fullfile(RUNCFG.paths.results,'analysis'),'dir'), mkdir(fullfile(RUNCFG.paths.results,'analysis')); end
    RUNST = fullfile(R,'paper_runs','logs',['run_pc_' RUNLIST{RUNV} ternaryTest(RUNCFG.test) '.txt']);
    writelines(string(datetime('now')) + "  start " + RUNLIST{RUNV}, RUNST, 'WriteMode', 'append');
    for RUNK = 1:numel(RUNSTAGES)
        try
            setenv('BIEXO_VARIANT', RUNLIST{RUNV});
            if RUNCFG.reduced && strcmp(RUNSTAGES{RUNK}, 'stage6_loo_group'), continue; end
            run(fullfile(R,'paper_runs',[RUNSTAGES{RUNK} '.m']));
            writelines(string(datetime('now')) + "  " + RUNSTAGES{RUNK} + " complete", RUNST, 'WriteMode', 'append');
        catch ME
            writelines(string(datetime('now')) + "  " + RUNSTAGES{RUNK} + " FAILED: " + ME.message, RUNST, 'WriteMode', 'append');
        end
    end
    writelines(string(datetime('now')) + "  DONE " + RUNLIST{RUNV}, RUNST, 'WriteMode', 'append');
end

function s = ternaryTest(t)
if t, s = '_TEST'; else, s = ''; end
end
