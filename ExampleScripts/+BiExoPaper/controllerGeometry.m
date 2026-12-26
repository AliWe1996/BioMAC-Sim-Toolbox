function [startAngle, endAngle, skew, conc] = controllerGeometry(cfg, ctx, theta)
%CONTROLLERGEOMETRY Bezier controller geometry for a parameter vector theta.
%
%   [startAngle, endAngle, skew, conc] = BiExoPaper.controllerGeometry(cfg, ctx, theta)
%
%   cfg.theta.param = 'shape' (v1/v2): theta = [skewD skewP concD concP], the angles
%       are the thesis angles from Sim2 (ctx.startAngle, ctx.endAngle).
%   cfg.theta.param = 'timing' (v3):   theta = [concD concP onsetGap peakShift] (deg)
%       peak-torque angle = ctx.maxDF + peakShift
%       onset angle       = peak-torque angle - onsetGap
%       offset angle      = toe-off angle of Sim2 (unchanged), skews = 0.
%   Angles in rad, ordered as expected by Gait2dc_HumoAnkle: [dorsi plantar].
theta = theta(:)';
if isfield(cfg.theta, 'ctrl') && strcmp(cfg.theta.ctrl, 'time')
    % time-based controller: angles unused (model.timeProfile set in solveController)
    startAngle = ctx.startAngle; endAngle = ctx.endAngle; skew = [0 0]; conc = [0 0];
    return
end
if isfield(cfg.theta, 'param') && strcmp(cfg.theta.param, 'timing')
    d2r   = pi/180;
    peak  = ctx.maxDF + theta(4)*d2r;
    onset = peak - theta(3)*d2r;
    startAngle = [onset, peak];
    endAngle   = [peak, ctx.endAngle(2)];
    skew = [0 0];
    conc = theta(1:2);
else
    startAngle = ctx.startAngle;
    endAngle   = ctx.endAngle;
    skew = theta(1:2);
    conc = theta(3:4);
end
end
