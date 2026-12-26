% Diagnose why logged thesis costs do not reproduce (P4 deployed controller).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
S  = load('results_final/Par4/sim4a_bilevel_optimised.mat'); r = S.resultSim4; p = r.problem; m = p.model;
S2 = load('results_final/Par4/sim2_unpowered_walking.mat'); r2 = S2.result;
S3 = load('results_final/Par4/sim3_powered_default_walking.mat'); r3 = S3.result;
[sa,ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
td = TrackingData.loadStruct('data/ExoBilevel/par4_ExoBaseline.mat');
bw = td.participantMass; bh = td.participantHeight;
fprintf('stored: skew %s conc %s mass %.3f height %.4f\n', mat2str(m.skew,6), mat2str(m.concavity,6), m.bodymass, m.bodyheight);
fprintf('stored P0d %s P1d %s P2d %s | P0p %s P1p %s P2p %s\n', mat2str(m.P0dorsi,6), mat2str(m.P1dorsi,6), mat2str(m.P2dorsi,6), mat2str(m.P0plantar,6), mat2str(m.P1plantar,6), mat2str(m.P2plantar,6));
fprintf('now   : sa %s ea %s mass %.3f height %.4f\n', mat2str(sa,6), mat2str(ea,6), bw, bh);
fprintf('sim3 model: skew %s conc %s P0p %s P2p %s\n', mat2str(r3.problem.model.skew), mat2str(r3.problem.model.concavity), mat2str(r3.problem.model.P0plantar,6), mat2str(r3.problem.model.P2plantar,6));
m2 = Gait2dc_HumoAnkle(sa, ea, 0.5, 0.75*bw, m.skew, m.concavity, 'gait2dc_par.xls', bh, bw);
gait2dc('Set','Extra Mass',[2,0.7,0,0]); gait2dc('Set','Extra Mass',[3,0.7,0,0]);
fprintf('fresh P0d %s P1d %s P2d %s | P0p %s P1p %s P2p %s\n', mat2str(m2.P0dorsi,6), mat2str(m2.P1dorsi,6), mat2str(m2.P2dorsi,6), mat2str(m2.P0plantar,6), mat2str(m2.P1plantar,6), mat2str(m2.P2plantar,6));
try
    fprintf('param max abs diff %.3g\n', max(abs(m.parameter(:)-m2.parameter(:))));
catch e, disp(e.message); end
fprintf('stored extra mass scale %s, fresh %s\n', mat2str(m.mExtraScaleFactor), mat2str(m2.mExtraScaleFactor));
disp(fieldnames(p.objectiveTerms)');
for k = 1:numel(p.objectiveTerms), disp(p.objectiveTerms(k)); end
td = TrackingData.loadStruct('data/ExoBilevel/par4_ExoBaseline.mat');
tDur = td.variables.mean{strcmp(td.variables.name,'dur')};
tSpd = td.extractData('speed','speed').variables.mean{1};
pf = BIOROB2024.walking2D_fixedsteprate(m2, 1, fullfile(R,'paper_runs','diag_tmp'), td, tSpd, tDur, 1, fullfile(R,'results_final/Par4/sim3_powered_default_walking'), 1);
fprintf('nVars stored %d fresh %d\n', p.nVars, pf.nVars);
Xs = r.X;
fprintf('TOTAL MASS right after building fresh problem: %.3f\n', gait2dc('Get','Total Mass'));
cf = pf.confun(Xs);
fprintf('max |c| fresh-problem at stored X %.3g\n', max(abs(cf)));
fprintf('bounds diff X_lb %.3g X_ub %.3g\n', max(abs(p.X_lb-pf.X_lb)), max(abs(p.X_ub-pf.X_ub)));
disp(class(p.initialguess)); disp(p.initialguess);
% mass hypothesis: constraint violation at stored X with different extra masses
for em = [0 0.7 1.4]
    gait2dc('Set','Extra Mass',[2,em,0,0]); gait2dc('Set','Extra Mass',[3,em,0,0]);
    c1 = pf.confun(Xs);
    fprintf('extra mass %.1f per seg: total %.2f  max|c| at stored X %.3g\n', em, gait2dc('Get','Total Mass'), max(abs(c1)));
end
gait2dc('Set','Extra Mass',[2,0.7,0,0]); gait2dc('Set','Extra Mass',[3,0.7,0,0]);
S3x = r3.X; fprintf('sim3 X under fresh problem (exo mass 0.7): max|c| %.3g\n', max(abs(pf.confun(S3x))));
fprintf('stored problem log: %s\n', p.log);
