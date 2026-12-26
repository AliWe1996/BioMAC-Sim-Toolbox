% STAGE 5: retry failed KEY evaluations (default and thesis-deployed controller,
% prediction and Sim4b) with alternative initial guesses:
%   (1) corrected Sim2 solution, (2) torque continuation 0.25 -> 1 from Sim2,
%   (3) torque continuation from the participant's own initial guess.
% Results are written to jobs/stage5 with the same jobId; analysis prefers them
% over failed stage-2 rows.
R = fileparts(fileparts(mfilename('fullpath')));
cd(R); addpath(genpath(R));
clear ctxs
cfg = BiExoPaper.config();
isTiming = strcmp(cfg.theta.param, 'timing');
if ~isTiming, TO = BiExoPaper.thesisOptima(cfg); end
T = BiExoPaper.collectJobs(fullfile(cfg.paths.results,'jobs','stage2'));
outDir = fullfile(cfg.paths.results,'jobs','stage5'); if ~exist(outDir,'dir'), mkdir(outDir); end
for i = BiExoPaper.available(cfg)
    P = cfg.participants(i); id = string(P.id);
    ctx = BiExoPaper.loadContext(cfg, P);
    S2 = load(fullfile(cfg.paths.results, P.id, 'sim2_unpowered')); X2 = S2.result.X; clear S2
    if isTiming
        keys = {id + "_default", BiExoPaper.defaultTheta(cfg, ctx), "unpowered"};
    else
        dep = TO(TO.owner == id & TO.deployed, :);
        keys = {id + "_default", cfg.theta.default, "unpowered"; ...
                sprintf('%s_thesis_%s_s%d', id, id, dep.seed), dep.theta, "unpowered"; ...
                id + "_deployed_trackOptimised", dep.theta, "optimised"};
    end
    for k = 1:size(keys,1)
        jid = string(keys{k,1});
        r = T(T.jobId == jid, :);
        if isempty(r) || r.converged == 1 || isfile(fullfile(outDir, jid + ".mat")), continue; end
        fprintf('[%s] retry %s\n', id, jid);
        out = []; strategies = {'sim2', 'contSim2', 'contIG'};
        for s = 1:numel(strategies)
            c = ctx;
            switch strategies{s}
                case 'sim2'
                    c.X0 = X2; scales = 1;
                case 'contSim2'
                    c.X0 = X2; scales = [0.25 0.5 0.75 1];
                case 'contIG'
                    scales = [0.25 0.5 0.75 1];
            end
            for sc = scales
                cf = cfg; cf.inner.peakTorqueFrac = sc*cfg.inner.peakTorqueFrac;
                [o, Xs] = BiExoPaper.solveController(cf, c, keys{k,2}, char(keys{k,3}), char(jid), ...
                    char(fullfile(cfg.paths.results, P.id, "res_" + jid)));
                fprintf('   %s scale %.2f: %s %.4f\n', strategies{s}, sc, o.failMode, o.metCost);
                if ~o.converged, break; end
                c.X0 = Xs;
            end
            if o.converged
                out = o; out.jobId = jid; out.message = "retry:" + strategies{s};
                break;
            end
        end
        if isempty(out), out = o; out.jobId = jid; out.message = "retry failed"; end
        save(fullfile(outDir, jid + ".mat"), 'out');
    end
end
disp('STAGE5 DONE')
