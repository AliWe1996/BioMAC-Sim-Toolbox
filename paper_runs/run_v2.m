% Driver: full pipeline with the v2 inner loop (BioRob-style + exo mass + torque
% saturation, see BiExoPaper.config). All V2STAGES are resumable; results in results_paper_v2.
setenv('BIEXO_VARIANT', 'v2');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); assert(strcmp(cfg.variant,'v2'));
if ~exist(cfg.paths.results,'dir'), mkdir(cfg.paths.results); end
for i = 1:numel(cfg.participants), d = fullfile(cfg.paths.results, cfg.participants(i).id); if ~exist(d,'dir'), mkdir(d); end, end
if ~exist(fullfile(cfg.paths.results,'analysis'),'dir'), mkdir(fullfile(cfg.paths.results,'analysis')); end
V2ST = fullfile(R,'paper_runs','logs','run_v2_status.txt');
V2STAMP = @(msg) writelines(string(datetime('now')) + "  " + msg, V2ST, 'WriteMode', 'append');
V2STAMP("start v2");
V2STAGES = {'stage1_baselines','stage2_design','stage3_refine','stage4_final','stage5_retry','analysis','export_for_figures','export_gp_points'};
for V2K = 1:numel(V2STAGES)
    try
        setenv('BIEXO_VARIANT', 'v2');
        run(fullfile(R,'paper_runs',[V2STAGES{V2K} '.m']));
        V2STAMP(string(V2STAGES{V2K}) + " complete");
    catch ME
        V2STAMP(string(V2STAGES{V2K}) + " FAILED: " + ME.message);
    end
end
V2STAMP("ALL DONE");
