% Driver: stage 2 -> 3 -> 4 in one MATLAB process (all stages are resumable).
R = fileparts(fileparts(mfilename('fullpath')));
st = fullfile(R,'paper_runs','logs','run_stages234_status.txt');
stamp = @(msg) writelines(string(datetime('now')) + "  " + msg, st, 'WriteMode', 'append');
stamp("start");
run(fullfile(R,'paper_runs','stage2_design.m'));  stamp("stage2 done");
run(fullfile(R,'paper_runs','stage3_refine.m'));  stamp("stage3 done");
run(fullfile(R,'paper_runs','stage4_final.m'));   stamp("stage4 done");
