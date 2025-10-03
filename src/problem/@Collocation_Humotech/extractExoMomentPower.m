%======================================================================
%> @file @Result/extractJointAngles.m
%> @brief Result function to extract joint angles from result
%> @details
%> Details: Result::extractJointAngles()
%>
%> @author Anne Koelewijn
%> @date October, 2019
%======================================================================

% ======================================================================
%> @brief Function to extract joint angles from the result
%>
%> @details
%> Extract the joint angles from the result. 
%>
%> Example:
%> @code
%> jointAngles = result.extractJointAngles();
%> @endcode
%>
%> @param   obj         Result class object which should be used to extract data.
%>                      This object will not be manipulated.
%>
%> @retval  jointAngles vector of joint angles
% ======================================================================
function [Mexo, Pexo] = extractExoMomentPower(obj, X)

idxqr = find(and(strcmp(obj.model.states.type, 'q') ==1,strcmp(obj.model.states.name, 'ankle_angle_r') ==1));
idxql = find(and(strcmp(obj.model.states.type, 'q') ==1,strcmp(obj.model.states.name, 'ankle_angle_l') ==1));

idxdqr = find(and(strcmp(obj.model.states.type, 'qdot') ==1,strcmp(obj.model.states.name, 'ankle_angle_r') ==1));
idxdql = find(and(strcmp(obj.model.states.type, 'qdot') ==1,strcmp(obj.model.states.name, 'ankle_angle_l') ==1));

states = X(obj.idx.states);

state = obj.findExoState_atan([X(obj.idx.states(idxqr,:));X(obj.idx.states(idxql,:))], [X(obj.idx.states(idxqr+obj.model.nDofs,:));X(obj.idx.states(idxql+obj.model.nDofs,:))]);
state_r = state(:,1:obj.nNodes);
state_l = state(:,obj.nNodes+1:2*obj.nNodes);

Mexo = zeros(2,obj.nNodes);
for iNode = 1:obj.nNodes
    Mexo(1,iNode) = obj.model.findExoMoment(states(idxqr,iNode), state_r(:,iNode));
    Mexo(2,iNode) = obj.model.findExoMoment(states(idxql,iNode), state_l(:,iNode));
end

Pexo = Mexo.*states([idxdqr;idxdql],1:obj.nNodes);