function [aOld, aNew, nq] = onsetAngles(problem, X, frac)
%ONSETANGLES Dorsiflexion-phase start angle at the coded vs an intended onset.
%   BIOROB2024.findStartEndAngles builds the full-cycle ankle angle q by
%   concatenating the right and left half cycles (numel(q) = 2*nNodes) but
%   indexes it with round(0.3*nNodes), i.e. at ~15% of the gait cycle.
%   aOld reproduces that value; aNew is q at round(frac*numel(q)).
idxqr = find(strcmp(problem.model.states.name, 'ankle_angle_r'),1);
idxql = find(strcmp(problem.model.states.name, 'ankle_angle_l'),1);
q = [X(problem.idx.states(idxqr,1:problem.nNodes)); X(problem.idx.states(idxql,1:problem.nNodes))];
nq = numel(q);
aOld = q(round(0.3*problem.nNodes));
aNew = q(round(frac*nq));
end
