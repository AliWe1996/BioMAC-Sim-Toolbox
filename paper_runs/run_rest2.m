% Driver (restart after group-BO crash): stage 3 (personal BOs are complete and are
% skipped; group BO runs) -> stage 4 -> analysis
R = fileparts(fileparts(mfilename('fullpath')));
L = fullfile(R,'paper_runs','logs');
st = fullfile(L,'run_rest_status.txt');
stamp = @(msg) writelines(string(datetime('now')) + "  " + msg, st, 'WriteMode', 'append');
stamp("restart (run_rest2): stage3 group BO");
try
    run(fullfile(R,'paper_runs','stage3_refine.m'));  stamp("stage3 complete");
catch ME
    stamp("stage3 FAILED: " + ME.message);
end
try
    run(fullfile(R,'paper_runs','stage4_final.m'));   stamp("stage4 complete");
catch ME
    stamp("stage4 FAILED: " + ME.message);
end
try
    run(fullfile(R,'paper_runs','analysis.m'));       stamp("analysis complete");
catch ME
    stamp("analysis FAILED: " + ME.message);
end
stamp("ALL DONE");
