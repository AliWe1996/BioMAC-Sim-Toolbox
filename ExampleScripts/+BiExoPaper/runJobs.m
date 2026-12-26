function runJobs(cfg, ctxs, jobs, jobDir)
%RUNJOBS Evaluate a job table in parallel; one .mat per job (resumable).
%
%   jobs: table with columns jobId (string), pIdx (participant index into ctxs),
%         theta (1x4), trackCond (string), tag (string), save (logical)
if ~exist(jobDir,'dir'), mkdir(jobDir); end
done = false(height(jobs),1);
for k = 1:height(jobs)
    done(k) = exist(fullfile(jobDir, jobs.jobId(k) + ".mat"), 'file') == 2;
end
todo = find(~done);
fprintf('[runJobs] %d jobs, %d already done, %d to run (%s)\n', height(jobs), sum(done), numel(todo), char(datetime('now')));
if isempty(todo), return; end

J = jobs(todo,:);
nJ = height(J);
resDir = cfg.paths.results;
q = parallel.pool.DataQueue;
afterEach(q, @(s) fprintf('%s\n', s));
parfor k = 1:nJ
    ctx = ctxs(J.pIdx(k));
    saveFile = '';
    if J.save(k)
        saveFile = fullfile(resDir, ctx.id, "res_" + J.jobId(k));
    end
    out = BiExoPaper.solveController(cfg, ctx, J.theta(k,:), char(J.trackCond(k)), char(J.jobId(k)), char(saveFile));
    out.jobId = J.jobId(k);
    parsave(fullfile(jobDir, J.jobId(k) + ".mat"), out);
    send(q, sprintf('  %-34s %s cost %.4f %-14s %4.0fs  peakTau %.1f  (%s)', J.jobId(k), ctx.id, out.metCost, out.failMode, out.seconds, out.peakExoTorque, char(datetime('now','Format','HH:mm:ss'))));
end
end

function parsave(f, out) %#ok<INUSD>
save(f, 'out');
end
