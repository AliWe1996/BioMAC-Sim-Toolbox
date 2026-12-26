function out = biorobStanding(cfg, ctx, resFile)
%BIOROBSTANDING Standing solution (no exo, no mass) as first initial guess, as in BioRob 2024.
out = BiExoPaper.emptyOut(); out.participant = ctx.id; out.jobId = string(ctx.id) + "_standing"; t0 = tic;
try
    warning('off','all');
    model = Gait2dc(cfg.modelFile, ctx.bodyHeight, ctx.bodyMass);
    problem = BIOROB2024.standing2D(model, resFile);
    solver = IPOPT(); solver.setOptionField('print_level', 0);
    result = solver.solve(problem);
    out.ipoptStatus = result.info.status;
    if any(out.ipoptStatus == [0 1]), out.converged = 1; out.failMode = "optimal"; result.save(resFile);
    else, out.failMode = "ipopt_status_" + string(out.ipoptStatus); end
catch ME
    out.failMode = "exception"; out.message = string(ME.message);
end
out.seconds = toc(t0);
end
