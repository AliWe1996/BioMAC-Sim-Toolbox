% P1: inner-loop initial guess from the thesis-deployed controller (low torque until
% late in the dorsiflexion phase), continued from the thesis Sim4a solution (no mass)
% to the full exo mass, tracking the unpowered trial (= the inner-loop problem).
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
P = cfg.participants(1);
outDir = fullfile(cfg.paths.results, P.id);
S = load(fullfile(cfg.paths.thesis,'Par1','sim4a_bilevel optimised.mat')); fn = fieldnames(S); Xth = S.(fn{1}).X; clear S
S = load(fullfile(outDir,'sim2_unpowered')); r2 = S.result; clear S
[sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
TO = BiExoPaper.thesisOptima(cfg); th = TO.theta(TO.owner == "P1" & TO.deployed, :);
td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
bw = td.participantMass; bh = td.participantHeight;
tDur = td.variables.mean{strcmp(td.variables.name,'dur')};
tSpd = td.extractData('speed','speed').variables.mean{1};
solver = IPOPT(); solver.setOptionField('max_iter', cfg.inner.maxIter); solver.setOptionField('print_level', 0);
ok = false;
for start = {'thesisSim4a', 'sim2'}
    if strcmp(start{1}, 'thesisSim4a'), X0 = Xth; steps = [0 0.5 1]; else, X0 = r2.X; steps = 1; end
    for sc = steps
        rows = cfg.inner.exoMassRows; rows(:,2) = sc*rows(:,2);
        td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
        model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, cfg.inner.peakTorqueFrac*bw, th(1:2), th(3:4), cfg.modelFile, bh, bw);
        model.setExtraMass(rows);
        p = BiExoPaper.buildProblem(cfg, model, td, tSpd, tDur, X0, fullfile(cfg.paths.tmp,'P1_ig'), 1);
        model.setExtraMass(rows);
        r = solver.solve(p); ok = r.info.status == 0 || r.info.status == 1;
        fprintf('[P1] IG deployed from %s, mass %.2f: status %d, %d iter, cost %.4f\n', start{1}, sc, r.info.status, r.info.iter, p.getMetabolicCost(r.X));
        if ~ok, break; end
        X0 = r.X;
    end
    if ok, break; end
end
if ok
    assert(abs(gait2dc('Get','Total Mass') - bw - 2.8) < 1e-6);
    r.save(fullfile(outDir, 'ig_inner'));
    disp('STAGE1E DONE OK');
else
    disp('STAGE1E FAILED');
end
