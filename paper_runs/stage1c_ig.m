% For participants whose Sim3 (default controller tracking the powered trial) does not
% converge: build the inner-loop initial guess as the PREDICTED default solution
% (default controller, tracking the unpowered trial = the inner-loop problem itself),
% reached from Sim2 by torque continuation. Saved as ig_default_unpowered.mat.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
cfg = BiExoPaper.config();
k = str2double(getenv('BASE_P'));
P = cfg.participants(k);
outDir = fullfile(cfg.paths.results, P.id);
S = load(fullfile(outDir,'sim2_unpowered')); r2 = S.result; clear S
[sa, ea] = BIOROB2024.findStartEndAngles(r2.problem, r2.X);
td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
bw = td.participantMass; bh = td.participantHeight;
tDur = td.variables.mean{strcmp(td.variables.name,'dur')};
tSpd = td.extractData('speed','speed').variables.mean{1};
solver = IPOPT(); solver.setOptionField('max_iter', cfg.inner.maxIter); solver.setOptionField('print_level', 0);
steps = [0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0];
X0 = r2.X; ok = false;
for s = 1:numel(steps)
    td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
    model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, steps(s)*cfg.inner.peakTorqueFrac*bw, ...
        cfg.theta.default(1:2), cfg.theta.default(3:4), cfg.modelFile, bh, bw);
    model.setExtraMass(cfg.inner.exoMassRows);
    p = BiExoPaper.buildProblem(cfg, model, td, tSpd, tDur, X0, fullfile(cfg.paths.tmp, [P.id '_ig']), 1);
    model.setExtraMass(cfg.inner.exoMassRows);
    r = solver.solve(p);
    ok = r.info.status == 0 || r.info.status == 1;
    fprintf('[%s] IG continuation torque %.1f: status %d, %d iter, cost %.4f\n', P.id, steps(s), r.info.status, r.info.iter, p.getMetabolicCost(r.X));
    if ~ok
        % one retry with half step
        if s > 1
            mid = (steps(s-1)+steps(s))/2;
            model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, mid*cfg.inner.peakTorqueFrac*bw, ...
                cfg.theta.default(1:2), cfg.theta.default(3:4), cfg.modelFile, bh, bw);
            model.setExtraMass(cfg.inner.exoMassRows);
            td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
            p = BiExoPaper.buildProblem(cfg, model, td, tSpd, tDur, X0, fullfile(cfg.paths.tmp, [P.id '_ig']), 1);
            model.setExtraMass(cfg.inner.exoMassRows);
            rm = solver.solve(p);
            fprintf('[%s]   half step %.2f: status %d\n', P.id, mid, rm.info.status);
            if rm.info.status == 0 || rm.info.status == 1
                X0 = rm.X;
                td = TrackingData.loadStruct(fullfile(cfg.paths.data, P.unpowered));
                model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, steps(s)*cfg.inner.peakTorqueFrac*bw, ...
                    cfg.theta.default(1:2), cfg.theta.default(3:4), cfg.modelFile, bh, bw);
                model.setExtraMass(cfg.inner.exoMassRows);
                p = BiExoPaper.buildProblem(cfg, model, td, tSpd, tDur, X0, fullfile(cfg.paths.tmp, [P.id '_ig']), 1);
                model.setExtraMass(cfg.inner.exoMassRows);
                r = solver.solve(p); ok = r.info.status == 0 || r.info.status == 1;
                fprintf('[%s]   retry %.1f: status %d\n', P.id, steps(s), r.info.status);
            end
        end
        if ~ok, break; end
    end
    X0 = r.X;
end
if ok
    m = gait2dc('Get','Total Mass'); assert(abs(m - bw - 2.8) < 1e-6);
    r.save(fullfile(outDir, 'ig_default_unpowered'));
    disp('STAGE1C DONE OK');
else
    disp('STAGE1C FAILED');
end
