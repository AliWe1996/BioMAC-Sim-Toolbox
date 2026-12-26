% Driver: v3 = timing optimisation at 1 Nm/kg with the v2 inner loop (see BiExoPaper.config).
% All stages are resumable; results in results_paper_v3 (v2 results are not touched).
% Launch:  paper_runs/launch.sh run_v3      (do not start before Alex gives the go)
setenv('BIEXO_VARIANT', 'v3'); setenv('BIEXO_NOFIGS', '1');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); assert(strcmp(cfg.variant,'v3') && cfg.inner.peakTorqueFrac == 1.0);
if ~exist(cfg.paths.results,'dir'), mkdir(cfg.paths.results); end
V3ST = fullfile(R,'paper_runs','logs','run_v3_status.txt');
V3STAMP = @(msg) writelines(string(datetime('now')) + "  " + msg, V3ST, 'WriteMode', 'append');
V3STAMP("start v3");
V3STAGES = {'stage1_v3','stage2_design','stage3_refine','stage4_final','stage5_retry','analysis_v3'};
for V3K = 1:numel(V3STAGES)
    try
        setenv('BIEXO_VARIANT', 'v3');
        run(fullfile(R,'paper_runs',[V3STAGES{V3K} '.m']));
        V3STAMP(string(V3STAGES{V3K}) + " complete");
    catch ME
        V3STAMP(string(V3STAGES{V3K}) + " FAILED: " + ME.message);
    end
end
V3STAMP("ALL DONE");
