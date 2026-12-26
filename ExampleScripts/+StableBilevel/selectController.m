function sel = selectController(cfg, participantDir)
%SELECTCONTROLLER  Pick the deployed controller from all seeds (CHANGE 5).
%
%   sel = StableBilevel.selectController(cfg, participantDir)
%
%   The thesis rule was: discard runs with within-seed robustness R_i < 5%,
%   then take the run with the largest simulated cost reduction. Taking the
%   best of four draws when the seeds disagree by ~1.5% systematically
%   overstates the achievable reduction - a winner's curse. The concrete
%   symptom: for P4 the deployed controller beat its runner-up by 0.0337
%   W/kg in the log, and on re-solve the two were tied to within 0.0001.
%
%   Here we instead pool every converged evaluation from every seed into one
%   Gaussian process and take the minimiser of its posterior mean. This uses
%   4x the data, averages out the luck of any single run, and - because we
%   penalise posterior uncertainty - builds robustness into the objective
%   rather than filtering for it afterwards:
%
%       theta* = argmin  mu(theta) + lambda * sigma(theta)
%
%   lambda = 0 recovers plain posterior-mean selection.

if nargin < 1 || isempty(cfg), cfg = StableBilevel.config(); end
lambda = 1.0;   % penalty on posterior SD; 0 = pure posterior mean

logs = dir(fullfile(participantDir, 'bo_log_seed*.csv'));
if isempty(logs)
    error('StableBilevel:noLogs', 'No logs found in %s', participantDir);
end

T = table();
for k = 1:numel(logs)
    Tk = readtable(fullfile(participantDir, logs(k).name), 'Delimiter', ';');
    T = [T; Tk]; %#ok<AGROW>
end

ok = T(T.converged == 1 & ~isnan(T.metCost) & ...
       T.metCost < cfg.inner.maxPlausibleCost, :);
if height(ok) < 10
    error('StableBilevel:tooFewPoints', ...
          'Only %d converged evaluations in %s', height(ok), participantDir);
end

names = cfg.bo.freeParams;
X = zeros(height(ok), numel(names));
for k = 1:numel(names), X(:,k) = ok.(names{k}); end
y = ok.metCost;

% Pooled surrogate. A small non-zero noise floor is deliberate (CHANGE 4):
% forcing interpolation makes the GP fit the objective's roughness as signal.
gp = fitrgp(X, y, ...
    'KernelFunction',   'ardmatern52', ...
    'BasisFunction',    'constant', ...
    'Standardize',      true, ...
    'Sigma',            max(1e-3, 0.01*std(y)), ...
    'ConstantSigma',    false);

% Dense grid over the (now low-dimensional) search box.
d  = numel(names);
nG = round(200^(2/max(d,2)));
nG = max(nG, 40);
grids = cell(1, d);
[grids{:}] = ndgrid(linspace(cfg.bo.bounds(1), cfg.bo.bounds(2), nG));
G = zeros(numel(grids{1}), d);
for k = 1:d, G(:,k) = grids{k}(:); end

[mu, sd] = predict(gp, G);
score = mu + lambda*sd;
[~, iBest] = min(score);

thetaFree = G(iBest, :);
theta = StableBilevel.expandTheta(cfg, thetaFree);

% Compare against the thesis rule so the difference is visible in the report.
[bestEmpirical, iEmp] = min(y);
thetaEmpiricalFree = X(iEmp, :);

sel = struct();
sel.theta            = theta;
sel.thetaFree        = thetaFree;
sel.posteriorMean    = mu(iBest);
sel.posteriorSD      = sd(iBest);
sel.lambda           = lambda;
sel.nPointsPooled    = height(ok);
sel.nSeeds           = numel(logs);
sel.thetaEmpirical   = StableBilevel.expandTheta(cfg, thetaEmpiricalFree);
sel.costEmpirical    = bestEmpirical;
sel.selectionShift   = norm(thetaFree - thetaEmpiricalFree);
sel.optimismEstimate = mu(iBest) - bestEmpirical;   % >0 => empirical best was lucky

fprintf(['  pooled %d points from %d seeds | posterior-mean optimum ' ...
         '%.4f W/kg (SD %.4f)\n'], sel.nPointsPooled, sel.nSeeds, ...
        sel.posteriorMean, sel.posteriorSD);
fprintf(['  empirical best %.4f W/kg | optimism %+.4f W/kg | ' ...
         'selection shift %.3f\n'], ...
        sel.costEmpirical, sel.optimismEstimate, sel.selectionShift);
end
