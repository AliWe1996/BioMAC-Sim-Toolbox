function theta = expandTheta(cfg, tbl)
%EXPANDTHETA  Build the full 4-vector from the searched free parameters.
%
%   theta = StableBilevel.expandTheta(cfg, tbl)
%
%   tbl is either a one-row table from bayesopt or a numeric vector ordered
%   as cfg.bo.freeParams. Returns
%       theta = [skewDorsi, skewPlantar, concDorsi, concPlantar]
%
%   This indirection is what makes CHANGE 1 a config switch rather than a
%   code edit: set cfg.bo.freeParams to all four names to recover the thesis
%   4-D search, or to the two concavities for the stabilised 2-D search. The
%   inner solve always receives a full 4-vector either way.

order = {'skewDorsi', 'skewPlantar', 'concDorsi', 'concPlantar'};
theta = zeros(1, 4);

% Start from the fixed values (CHANGE 1: skews pinned at 0 by default).
fn = fieldnames(cfg.bo.fixedParams);
for k = 1:numel(fn)
    idx = find(strcmp(order, fn{k}), 1);
    if isempty(idx)
        error('StableBilevel:badFixedParam', ...
              'Unknown fixed parameter "%s"', fn{k});
    end
    theta(idx) = cfg.bo.fixedParams.(fn{k});
end

% Overwrite with the searched values.
for k = 1:numel(cfg.bo.freeParams)
    name = cfg.bo.freeParams{k};
    idx = find(strcmp(order, name), 1);
    if isempty(idx)
        error('StableBilevel:badFreeParam', ...
              'Unknown free parameter "%s"', name);
    end
    if istable(tbl)
        theta(idx) = tbl.(name);
    else
        theta(idx) = tbl(k);
    end
end
end
