% Driver: wait for running stage 2 + P1/P2 baselines, then stage 2 (remaining) -> 3 -> 4 -> analysis
R = fileparts(fileparts(mfilename('fullpath')));
L = fullfile(R,'paper_runs','logs');
st = fullfile(L,'run_rest_status.txt');
stamp = @(msg) writelines(string(datetime('now')) + "  " + msg, st, 'WriteMode', 'append');
stamp("waiting for stage2 (first batch) and P1/P2 baselines");
done2 = @() contains(fileread(fullfile(L,'stage2_design.log')), 'STAGE2 DONE');
doneB = @(k) isfile(fullfile(L, sprintf('stage1c_P%d.log',k))) && ...
    contains(fileread(fullfile(L, sprintf('stage1c_P%d.log',k))), 'STAGE1C');
while ~(done2() && doneB(1) && doneB(2))
    pause(60);
end
stamp("starting stage2 (remaining participants)");
run(fullfile(R,'paper_runs','stage2_design.m'));  stamp("stage2 complete");
run(fullfile(R,'paper_runs','stage3_refine.m'));  stamp("stage3 complete");
run(fullfile(R,'paper_runs','stage4_final.m'));   stamp("stage4 complete");
try
    run(fullfile(R,'paper_runs','analysis.m'));   stamp("analysis complete");
catch ME
    stamp("analysis failed: " + ME.message);
end
stamp("ALL DONE");
