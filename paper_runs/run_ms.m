% Multi-start re-evaluation (stage 7) for v3fix and v3mus. Launch: paper_runs/launch.sh run_ms
R = fileparts(fileparts(mfilename('fullpath')));
for RMV = ["v3fix","v3mus"]
    st = fullfile(R,'paper_runs','logs',"run_" + RMV + "_status.txt");
    try
        setenv('BIEXO_VARIANT', RMV); setenv('BIEXO_NOFIGS','1');
        run(fullfile(R,'paper_runs','stage7_multistart.m'));
        writelines(string(datetime('now')) + "  stage7_multistart complete", st, 'WriteMode','append');
    catch ME
        writelines(string(datetime('now')) + "  stage7_multistart FAILED: " + ME.message, st, 'WriteMode','append');
    end
    clearvars -except R RMV
end
