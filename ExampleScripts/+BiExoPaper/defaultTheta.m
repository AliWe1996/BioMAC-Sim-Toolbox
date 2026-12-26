function th = defaultTheta(cfg, ctx)
%DEFAULTTHETA Default controller of a participant in the variant's parameter space.
%   'shape':  cfg.theta.default.
%   'timing': [0.4 0 gap -5] with gap = (maxDF - 5 deg) - angle at 15% GC, i.e. exactly
%             the thesis default geometry (can be negative: P3/P4, outside the search space).
th = cfg.theta.default;
if isfield(cfg.theta, 'ctrl') && strcmp(cfg.theta.ctrl, 'time'), return; end   % generic profile, same for everyone
if isfield(cfg.theta, 'param') && strcmp(cfg.theta.param, 'timing')
    th(3) = (ctx.startAngle(2) - ctx.startAngle(1))*180/pi;
end
end
