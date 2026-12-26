% Diagnose Sim3 non-convergence for P1 (and P2): full IPOPT output, 8000 iterations
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
pid = getenv('DIAG_P'); if isempty(pid), pid = '1'; end
P = cfg.participants(str2double(pid));
outDir = fullfile(cfg.paths.results, P.id);
S = load(fullfile(outDir,'sim2_unpowered')); r2 = S.result; clear S
[sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
td2 = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
bw = td2.participantMass; bh = td2.participantHeight;
tDur = td2.variables.mean{strcmp(td2.variables.name,'dur')};
tSpd = td2.extractData('speed','speed').variables.mean{1};
td3 = TrackingData.loadStruct(fullfile(cfg.paths.data, P.powered));
fprintf('dur unpowered %.4f, powered %.4f\n', tDur, td3.variables.mean{strcmp(td3.variables.name,'dur')});
model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, cfg.inner.peakTorqueFrac*bw, [0 0], [0.4 0], cfg.modelFile, bh, bw);
model.setExtraMass(cfg.inner.exoMassRows);
name = fullfile(cfg.paths.results,'tmp',['diag_sim3_' P.id]);
p3 = BiExoPaper.buildProblem(cfg, model, td3, tSpd, tDur, r2.X, name, 1);
model.setExtraMass(cfg.inner.exoMassRows);
solver = IPOPT(); solver.setOptionField('max_iter', 8000); solver.setOptionField('print_level', 5);
r = solver.solve(p3);
fprintf('STATUS %d  iter %d  cost %.4f\n', r.info.status, r.info.iter, p3.getMetabolicCost(r.X));
if r.info.status == 0 || r.info.status == 1
    r.save(fullfile(outDir, 'sim3_powered_default'));
    disp('SAVED SIM3');
end
