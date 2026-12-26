% ======================================================================
%> @file @BIOROB2024/findStartEndAngles.m
%> @brief Function to compute the exoskeleton activation state using atan transitions
%>
%> @authors Anne Koelewijn, Alexander Weiss
%> @date 2024
% ======================================================================

% ======================================================================
%> @brief Function to determine the start and end joint angles for dorsi
%>          and plantar phases
%>
%> @details
%> This function extracts the relevant start and end joint angles during the
%> optimization and the corresponding current solution vector X.
%> These angles define the boundaries of a movement phase and are typically
%> used to parameterize exoskeleton torque profiles.
%>
%> @param   problem     Struct: Problem definition containing setup and model
%>                      information
%> @param   X           Double array: Optimization solution vector containing
%>                      states and controls
%>
%> @retval  startAngle  Double: Starting joint angle of the phases
%> @retval  endAngle    Double: Ending joint angle of the phases
% ======================================================================

function [startAngle, endAngle] = findStartEndAngles(problem, X)
if ~problem.isSymmetric
    error('Only works for symmetric gait cycles')
end
idxqr = find(strcmp(problem.model.states.name, 'ankle_angle_r') ==1,1);
idxql = find(strcmp(problem.model.states.name, 'ankle_angle_l') ==1,1);
idxFr = find(and(contains(problem.model.states.name, '_r') ==1,strcmp(problem.model.states.type, 'Fy') ==1));
idxFl = find(and(contains(problem.model.states.name, '_l') ==1,strcmp(problem.model.states.type, 'Fy') ==1));

q = [X(problem.idx.states(idxqr,1:problem.nNodes));X(problem.idx.states(idxql,1:problem.nNodes))];
F = [sum(X(problem.idx.states(idxFr,1:problem.nNodes))) sum(X(problem.idx.states(idxFl,1:problem.nNodes)))];
torqueOnset = round(0.3*problem.nNodes); %start at 30% of gait cycle length
torqueOffset = find(F(length(F)/2:end) < 0.03,1)+length(F)/2; %torque ends at toe-off
startDorsiAngle = q(torqueOnset);
endPlantarAngle = q(torqueOffset);
maxTorqueAngle = max(q);

maxAngle = maxTorqueAngle - 5*(pi/180); %reduce by 5 degrees since ROM is smaller with exo on

% Dorsi, Plantar
startAngle = [startDorsiAngle, maxAngle];
endAngle = [maxAngle, endPlantarAngle];
end