function out = sensJob(cfg, ctx, job, saveFile)
%SENSJOB One job of the sensitivity stage (stage 6).
%   job.kind  'sim2'  unpowered-exo reference without exo mass
%             'ctrl'  controller job.theta, unpowered tracking
%   job.cond  'noMass'  exo mass removed (geometry unchanged)
%             'onset30' dorsiflexion onset angle taken at 30% GC (mass kept)
%   job.X0    initial guess (numeric)
%   Failed controller solves are retried by torque continuation from Sim2.
t0 = tic;
cf = cfg;
if strcmp(job.cond, 'noMass'), cf.inner.exoMassRows = zeros(0,4); end
switch job.kind
    case 'sim2'
        out = BiExoPaper.emptyOut();
        out.participant = ctx.id; out.tag = string(job.cond); out.trackCond = "unpowered";
        try
            warning('off','all');
            td = TrackingData.loadStruct(fullfile(cf.paths.data, ctx.files.unpowered));
            model = Gait2dc(cf.modelFile, ctx.bodyHeight, ctx.bodyMass);
            if isfield(ctx,'musSD') && ~isempty(ctx.musSD)
                BiExoPaper.randomiseMuscles(model, ctx.musSD);
            end
            model.setExtraMass(cf.inner.exoMassRows);
            if ~exist(cf.paths.tmp,'dir'), mkdir(cf.paths.tmp); end
            name = fullfile(cf.paths.tmp, sprintf('%s_%s_%d', ctx.id, char(job.jobId), feature('getpid')));
            problem = BiExoPaper.buildProblem(cf, model, td, ctx.targetSpeed, ctx.targetDuration, job.X0, name, 0);
            model.setExtraMass(cf.inner.exoMassRows);
            expected = ctx.bodyMass + 2*sum(cf.inner.exoMassRows(:,2));
            assert(abs(gait2dc('Get','Total Mass') - expected) < cf.inner.massTol, 'mass pre');
            solver = IPOPT();
            solver.setOptionField('max_iter', cf.inner.maxIter);
            solver.setOptionField('print_level', 0);
            result = solver.solve(problem);
            out.totalMass = gait2dc('Get','Total Mass');
            assert(abs(out.totalMass - expected) < cf.inner.massTol, 'mass post');
            out.ipoptStatus = result.info.status;
            if any(out.ipoptStatus == [0 1])
                out.metCost = real(problem.getMetabolicCost(result.X));
                out.converged = 1; out.failMode = "optimal";
                result.save(fullfile(cf.paths.results, ctx.id, "sens_" + string(job.jobId)));
            else
                out.failMode = "ipopt_status_" + string(out.ipoptStatus);
            end
            try, delete([name '*']); catch, end
        catch ME
            out.failMode = "exception"; out.message = string(ME.message);
        end
    case 'ctrl'
        c = ctx; c.X0 = job.X0;
        if strcmp(job.cond, 'onset30'), c.startAngle(1) = job.startDorsi; end
        out = BiExoPaper.solveController(cf, c, job.theta, 'unpowered', char(job.jobId), '');
        if ~out.converged && ~(isfield(job,'noRetry') && job.noRetry)
            c.X0 = ctx.X2; msg = "retry contSim2";
            for sc = [0.25 0.5 0.75 1]
                cc = cf; cc.inner.peakTorqueFrac = sc*cf.inner.peakTorqueFrac;
                [o, Xs] = BiExoPaper.solveController(cc, c, job.theta, 'unpowered', char(job.jobId), '');
                if ~o.converged, msg = msg + sprintf(" failed at %.2f", sc); break; end
                c.X0 = Xs;
            end
            o.message = msg; out = o;
        end
end
out.jobId = string(job.jobId);
out.seconds = toc(t0);
if nargin > 3 && ~isempty(saveFile), save(saveFile, 'out'); end
end
