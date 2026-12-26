% Runs the two agreed runs back to back: v3fix (incl. leave-one-out group BO), then v3mus.
% Launch: paper_runs/launch.sh run_next     (start only after Alex's go)
R = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(R,'paper_runs','run_v3fix.m'));
clearvars -except R
run(fullfile(R,'paper_runs','run_v3mus.m'));
