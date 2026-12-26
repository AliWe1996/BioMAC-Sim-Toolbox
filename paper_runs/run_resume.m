% Resume after the shutdown in the night of 2026-11-02/03:
%   v3fix: stage6_loo_group (P1-P6 cached, P7 resumes at group eval 28) + export_figdata_v3
%   then the full v3mus run.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
setenv('BIEXO_VARIANT','v3fix'); setenv('BIEXO_NOFIGS','1');
RST = fullfile(R,'paper_runs','logs','run_v3fix_status.txt');
for RK = {'stage6_loo_group','export_figdata_v3'}
    try
        setenv('BIEXO_VARIANT','v3fix');
        run(fullfile(R,'paper_runs',[RK{1} '.m']));
        writelines(string(datetime('now')) + "  " + RK{1} + " complete (resumed)", RST, 'WriteMode','append');
    catch ME
        writelines(string(datetime('now')) + "  " + RK{1} + " FAILED (resumed): " + ME.message, RST, 'WriteMode','append');
    end
end
writelines(string(datetime('now')) + "  ALL DONE", RST, 'WriteMode','append');
clearvars -except R
run(fullfile(R,'paper_runs','run_v3mus.m'));
