% Post-processing of the v2 run (analysis + exports), after the MATLAB crash in the
% analysis figure export (segmentation violation in exportgraphics under batch mode).
setenv('BIEXO_VARIANT', 'v2'); setenv('BIEXO_NOFIGS', '1');
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
V2ST = fullfile(R,'paper_runs','logs','run_v2_status.txt');
V2STAMP = @(msg) writelines(string(datetime('now')) + "  " + msg, V2ST, 'WriteMode', 'append');
V2STAGES = {'analysis','export_for_figures','export_gp_points'};
for V2K = 1:numel(V2STAGES)
    try
        setenv('BIEXO_VARIANT', 'v2'); setenv('BIEXO_NOFIGS', '1');
        run(fullfile(R,'paper_runs',[V2STAGES{V2K} '.m']));
        V2STAMP(string(V2STAGES{V2K}) + " complete");
    catch ME
        V2STAMP(string(V2STAGES{V2K}) + " FAILED: " + ME.message);
    end
end
V2STAMP("ALL DONE");
