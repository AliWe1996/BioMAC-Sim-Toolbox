function out = sensRetry(cfg, ctx, job, saveFile)
%SENSRETRY Retry of a failed stage-6 job by continuation in the changed quantity.
%   noMass  : start from the with-mass solution of the same controller and
%             remove the mass in steps (1 -> 0.5 -> 0 of the exo mass)
%   onset30 : start from the coded-onset solution of the same controller and
%             move the dorsiflexion start angle in steps (0.5 -> 1)
%   sim2    : unpowered reference without mass, started from Sim1 (no exo)
t0 = tic;
switch job.kind
    case 'sim2'
        out = BiExoPaper.sensJob(cfg, ctx, job);   % job.X0 = Sim1 solution
        out.message = "retry from Sim1";
    case 'ctrl'
        c = ctx; c.X0 = job.X0; msg = "retry continuation";
        if strcmp(job.cond, 'noMass'), steps = [0.5 0]; else, steps = [0.5 1]; end
        for s = steps
            cf = cfg;
            if strcmp(job.cond, 'noMass')
                rows = cfg.inner.exoMassRows; rows(:,2) = s*rows(:,2);
                if s == 0, rows = zeros(0,4); end
                cf.inner.exoMassRows = rows;
            else
                c.startAngle(1) = job.aOld + s*(job.aNew - job.aOld);
            end
            [out, Xs] = BiExoPaper.solveController(cf, c, job.theta, 'unpowered', char(job.jobId), '');
            if ~out.converged, msg = msg + sprintf(" failed at %.2f", s); break; end
            c.X0 = Xs;
        end
        out.message = msg;
end
out.jobId = string(job.jobId);
out.seconds = toc(t0);
if nargin > 3 && ~isempty(saveFile), save(saveFile, 'out'); end
end
