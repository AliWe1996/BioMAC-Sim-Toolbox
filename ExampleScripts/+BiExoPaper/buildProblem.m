function problem = buildProblem(cfg, model, trackingData, targetSpeed, targetDuration, X0, name, isExo)
%BUILDPROBLEM Gait OCP identical to BIOROB2024.walking2D_fixedsteprate,
%   except that the initial guess is either a numeric X (no file is loaded,
%   so the gait2dc mex is not re-initialised) or a result filename, and the
%   live objective plot is disabled.

nNodes = cfg.inner.nNodes;
if isExo
    problem = Collocation_Humotech(model, nNodes, cfg.inner.euler, name, 0);
else
    problem = Collocation(model, nNodes, cfg.inner.euler, name, 0);
end

xmin = repmat(model.states.xmin, 1, nNodes+1);
xmax = repmat(model.states.xmax, 1, nNodes+1);
xmax(model.extractState('q', 'pelvis_tx'), 1) = 0;
xmin(model.extractState('q', 'pelvis_tx'), 1) = 0;
problem.addOptimVar('states', xmin, xmax);
problem.addOptimVar('controls', repmat(model.controls.xmin,1,nNodes+1), repmat(model.controls.xmax,1,nNodes+1));
problem.addOptimVar('speed', 0, 5);

if cfg.inner.isSymmetric
    trackingData.resampleData(nNodes*2);
    trackingData.useHalfGaitCycleData();
    targetDuration = targetDuration/2;
else
    trackingData.resampleData(nNodes);
end
problem.addOptimVar('dur', targetDuration, targetDuration);

% Initial guess: after all optimisation variables are defined
if isnumeric(X0)
    assert(numel(X0) == problem.nVars, 'BiExoPaper:IGsize', ...
        'Initial guess has %d entries, problem has %d variables.', numel(X0), problem.nVars);
    problem.makeinitialguess(X0(:));
else
    problem.makeinitialguess(X0);
end

GRFSignals   = {'GRF_x_r','GRF_y_r','GRF_x_l','GRF_y_l'};
AngleSignals = {'hip_flexion_r','knee_angle_r','ankle_angle_r','hip_flexion_l','knee_angle_l','ankle_angle_l'};
nAll = numel(GRFSignals) + numel(AngleSignals);
problem.addObjective(@trackGRF,    cfg.inner.Wtrack*numel(GRFSignals)/nAll,   trackingData.extractData('GRF', GRFSignals));
problem.addObjective(@trackAngles, cfg.inner.Wtrack*numel(AngleSignals)/nAll, trackingData.extractData('angle', AngleSignals));
problem.addObjective(@effortTermMuscles, cfg.inner.Weffort, 'equal', cfg.inner.effortExp);
problem.addObjective(@regTerm, cfg.inner.Wreg);

problem.addConstraint(@dynamicConstraints, repmat(model.constraints.fmin,1,nNodes), repmat(model.constraints.fmax,1,nNodes));
problem.addConstraint(@periodicityConstraint, zeros(model.nStates+model.nControls,1), zeros(model.nStates+model.nControls,1), cfg.inner.isSymmetric);
problem.addConstraint(@speedConstraint, 0, 0, targetSpeed);
problem.addConstraint(@durationConstraint, 0, 0, targetDuration);
end
