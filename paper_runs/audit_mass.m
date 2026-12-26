% Audit: which exoskeleton mass does each stored thesis solution satisfy?
% For every stored result, evaluate the dynamic constraints at the stored X
% (a) in the MEX state right after loading (no extra mass) and
% (b) after adding 0.7 kg to shank and foot (the intended 1.4 kg/leg).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
files = {'sim1_no_exo_walking','sim2_unpowered_walking','sim3_powered_default_walking','sim4a_bilevel_optimised','sim4b_optimized_experimental_Wt1p00'};
out = fullfile(R,'paper_runs','audit_mass.csv');
fid = fopen(out,'w'); fprintf(fid,'participant;sim;massAfterLoad;maxC_noExtra;maxC_withExo;metCost\n'); fclose(fid);
for k = 1:7
    for f = 1:numel(files)
        fn = fullfile(R, sprintf('results_final/Par%d', k), [files{f} '.mat']);
        if ~exist(fn,'file'), fn = strrep(fn,'_optimised','  optimised'); fn = strrep(fn, 'bilevel  optimised','bilevel optimised'); end
        if ~exist(fn,'file'), fprintf('missing %s\n', fn); continue; end
        S = load(fn); nm = fieldnames(S); r = S.(nm{1});
        p = r.problem;
        m0 = gait2dc('Get','Total Mass');
        c0 = max(abs(p.confun(r.X)));
        gait2dc('Set','Extra Mass',[2,0.7,0,0]); gait2dc('Set','Extra Mass',[3,0.7,0,0]);
        c1 = max(abs(p.confun(r.X)));
        mc = p.getMetabolicCost(r.X);
        fprintf('P%d %-36s mass %.2f  |c| noExtra %.2e  withExo %.2e  cost %.4f\n', k, files{f}, m0, c0, c1, mc);
        fid = fopen(out,'a'); fprintf(fid,'P%d;%s;%.3f;%.3e;%.3e;%.5f\n', k, files{f}, m0, c0, c1, mc); fclose(fid);
        clear S r p
    end
end
disp('AUDIT DONE')
