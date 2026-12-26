function [out, Xsol] = solveController(cfg, ctx, theta, trackCond, tag, saveFile)
%SOLVECONTROLLER One inner-loop solve: gait OCP with the Humotech controller theta.
%
%   out = BiExoPaper.solveController(cfg, ctx, theta, trackCond, tag, saveFile)
%
%   ctx        participant context from BiExoPaper.loadContext
%   theta      [skewDorsi skewPlantar concDorsi concPlantar] (v1/v2) or
%              [concDorsi concPlantar onsetGap peakShift] (v3), see controllerGeometry
%   trackCond  'unpowered' (prediction, as in the bilevel optimisation),
%              'powered' (measured default trial, Exp 1) or
%              'optimised' (measured optimised trial, Exp 2)
%   tag        string used for logging
%   saveFile   '' or a filename (without .mat) to save the full Result
%
%   Returns a struct of scalars (cost, status, mechanics). Never throws:
%   failures are reported in out.failMode with metCost = NaN.

t0 = tic;
Xsol = [];
out = BiExoPaper.emptyOut();
out.participant = ctx.id; out.tag = string(tag); out.trackCond = string(trackCond);
out.theta = theta(:)';
lw = lastwarn; %#ok<NASGU>
warning('off','all');

try
    td = TrackingData.loadStruct(fullfile(cfg.paths.data, ctx.files.(trackCond)));

    [sa, ea, skew, conc] = BiExoPaper.controllerGeometry(cfg, ctx, theta);
    model = Gait2dc_HumoAnkle(sa, ea, cfg.inner.minTorque, ...
        cfg.inner.peakTorqueFrac*ctx.bodyMass, skew, conc, ...
        cfg.modelFile, ctx.bodyHeight, ctx.bodyMass);
    if isfield(cfg.inner,'torqueSatEps'), model.satEps = cfg.inner.torqueSatEps; end
    if isfield(cfg.theta,'ctrl') && strcmp(cfg.theta.ctrl,'time')
        model.timeProfile = [theta(:)' cfg.inner.peakTorqueFrac*ctx.bodyMass];   % [peak rise fall] %GC + peak Nm
    end
    if isfield(ctx,'musSD') && ~isempty(ctx.musSD)
        BiExoPaper.randomiseMuscles(model, ctx.musSD);   % stage 7: randomised muscle parameters
    end
    model.setExtraMass(cfg.inner.exoMassRows);

    if ~exist(cfg.paths.tmp,'dir'), mkdir(cfg.paths.tmp); end
    name = fullfile(cfg.paths.tmp, sprintf('%s_%s_%d', ctx.id, char(tag), feature('getpid')));
    problem = BiExoPaper.buildProblem(cfg, model, td, ctx.targetSpeed, ctx.targetDuration, ctx.X0, name, 1);

    % Guard: re-assert the exo mass right before solving
    model.setExtraMass(cfg.inner.exoMassRows);
    expected = ctx.bodyMass + 2*sum(cfg.inner.exoMassRows(:,2));
    mPre = gait2dc('Get','Total Mass');
    assert(abs(mPre - expected) < cfg.inner.massTol, 'BiExoPaper:mass', ...
        'Mass before solve %.4f, expected %.4f', mPre, expected);

    solver = IPOPT();
    solver.setOptionField('max_iter', cfg.inner.maxIter);
    solver.setOptionField('print_level', 0);
    result = solver.solve(problem);

    mPost = gait2dc('Get','Total Mass');
    assert(abs(mPost - expected) < cfg.inner.massTol, 'BiExoPaper:mass', ...
        'Mass after solve %.4f, expected %.4f', mPost, expected);
    out.totalMass = mPost;

    st = result.info.status;
    out.ipoptStatus = st;
    if isfield(result.info,'iter'), out.nIter = result.info.iter; end
    out.maxConViol = max(abs(problem.confun(result.X) - ...
        min(max(problem.confun(result.X), problem.c_lb), problem.c_ub)));

    try, out.objTotal = problem.objfun(result.X); catch, end   % inner objective J (multi-start selection)
    if st == 0 || st == 1
        mc = real(problem.getMetabolicCost(result.X));
        if ~isfinite(mc) || mc <= 0
            out.failMode = "invalid_cost";
        elseif mc > cfg.inner.maxPlausibleCost
            out.failMode = "degenerate_cost";
        else
            out.metCost = mc; out.converged = 1;
            out.failMode = string(ternary(st == 0, 'optimal', 'acceptable'));
            out = BiExoPaper.extractMechanics(problem, result.X, out);
        end
    else
        out.failMode = "ipopt_status_" + string(st);
    end

    if out.converged, Xsol = result.X; end
    if ~isempty(saveFile) && out.converged
        result.save(saveFile);
    end
catch ME
    out.failMode = "exception";
    out.message = string(ME.message);
end
out.seconds = toc(t0);
% clean ipopt log
try, delete([name '*']); catch, end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
