function out = innerSolve(cfg, ctx, theta)
%INNERSOLVE  One inner-loop trajectory optimisation at controller theta.
%
%   out = StableBilevel.innerSolve(cfg, ctx, theta)
%
%   theta is the FULL four-element vector
%       [skewDorsi, skewPlantar, concDorsi, concPlantar]
%   regardless of how many parameters the outer loop is currently searching;
%   StableBilevel.expandTheta builds it from the free parameters.
%
%   Returns a struct with metCost, converged, nIter, failMode and timing.
%   A failed solve returns metCost = NaN so that the outer loop treats it as
%   a missing observation rather than a high-cost region.
%
%   IMPORTANT: do not wrap the solver call in evalc. IPOPT's exit status is
%   parsed from a diary capture and evalc intercepts the output, which makes
%   every solve report 'unknown_exit' with nIter = -1.

t0 = tic;

% Fresh load: walking2D_fixedsteprate resamples and mutates the object.
trackingData = TrackingData.loadStruct(ctx.trackingPath);

model_exo = Gait2dc_HumoAnkle(ctx.startAngle, ctx.endAngle, ...
        cfg.inner.minTorque, cfg.inner.peakTorqueFrac*ctx.bodyMass, ...
        [theta(1) theta(2)], [theta(3) theta(4)], ...
        cfg.paths.modelFile, ctx.bodyHeight, ctx.bodyMass);

gait2dc('Set', 'Extra Mass', [2, cfg.inner.exoMassShank, 0, 0]);
gait2dc('Set', 'Extra Mass', [3, cfg.inner.exoMassFoot,  0, 0]);

expectedMass = ctx.bodyMass + 2*cfg.inner.exoMassShank + 2*cfg.inner.exoMassFoot;
actualMass   = gait2dc('Get', 'Total Mass');
if abs(actualMass - expectedMass) > 0.01
    error('StableBilevel:MassMismatch', ...
          'Expected %.2f kg, got %.2f kg', expectedMass, actualMass);
end

problemExo = BIOROB2024.walking2D_fixedsteprate(model_exo, cfg.inner.Wtrack, ...
        fullfile(ctx.outDir, 'inner'), trackingData, ...
        ctx.targetSpeed, ctx.targetDuration, cfg.inner.isSymmetric, ...
        ctx.initialGuessFile, 1);

solver = IPOPT();
solver.setOptionField('max_iter', cfg.inner.maxIter);
if ~isempty(cfg.inner.ipoptTol)
    solver.setOptionField('tol', cfg.inner.ipoptTol);   % CHANGE 6
end

%% ── Solve with diary capture ────────────────────────────────────────────────
diaryFile = [tempname '.iplog'];
prevFile  = get(0, 'DiaryFile');
prevOn    = strcmp(get(0, 'Diary'), 'on');
if prevOn, diary off; end

metCost = NaN; converged = 0; failMode = 'unset'; result = [];
threw = false;

diary(diaryFile); diary on;
try
    result = solver.solve(problemExo);
catch ME
    diary off;
    threw = true; failMode = 'matlab_exception';
    fprintf('    exception: %s\n', ME.message);
end
diary off;
if prevOn, diary(prevFile); diary on; end

txt = '';
if exist(diaryFile, 'file')
    fid = fopen(diaryFile, 'r');
    if fid > 0, txt = fread(fid, '*char')'; fclose(fid); end
    try; delete(diaryFile); catch; end
end

tok = regexp(txt, 'Number of Iterations\.+:\s*(\d+)', 'tokens');
if isempty(tok), nIter = -1; else, nIter = str2double(tok{1}{1}); end

%% ── Classify exit ───────────────────────────────────────────────────────────
if ~threw
    if contains(txt, 'Maximum Number of Iterations Exceeded')
        failMode = 'max_iter';
    elseif contains(txt, 'Restoration Failed')
        failMode = 'restoration_failed';
    elseif contains(txt, 'Infeasible Problem Detected') || ...
           contains(txt, 'Converged to a point of local infeasibility')
        failMode = 'infeasible';
    elseif contains(txt, 'error when executing the Jacobian callback') || ...
           contains(txt, 'IpoptException')
        failMode = 'ipopt_callback_error';
    elseif contains(txt, 'Optimal Solution Found') || ...
           contains(txt, 'Solved To Acceptable Level')
        raw = real(result.problem.getMetabolicCost(result.X));
        if isnan(raw) || isinf(raw) || raw <= 0
            failMode = 'invalid_cost';
        elseif raw > cfg.inner.maxPlausibleCost
            % Five solves in the original campaign reported 'optimal' with
            % costs up to 21.3 W/kg. Treat these as failures, not data.
            failMode = 'degenerate_cost';
        else
            metCost = raw; converged = 1;
            if contains(txt, 'Optimal Solution Found')
                failMode = 'optimal';
            else
                failMode = 'acceptable';
            end
        end
    else
        failMode = 'unknown_exit';
    end
end

out = struct('metCost', metCost, 'converged', converged, 'nIter', nIter, ...
             'failMode', failMode, 'seconds', toc(t0), 'theta', theta(:)');
end
