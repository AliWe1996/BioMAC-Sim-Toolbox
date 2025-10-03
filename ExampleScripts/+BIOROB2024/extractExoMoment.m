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
%> @param   result      Result class resultect which should be used to extract data.
%>                      This resultect will not be manipulated.
%>
%> @retval  jointAngles vector of joint angles
% ======================================================================
function [Mexo, moments] = extractExoMoment(result)

idx1 = find(strcmp(result.problem.model.states.name, 'ankle_angle_r') ==1,1);
idx2 = find(strcmp(result.problem.model.states.name, 'ankle_angle_l') ==1,1);

X = result.X;
states = result.X(result.problem.idx.states);
if isa(result.problem.model, 'Gait2dc_HumoAnkle')
    state = result.problem.findExoState_atan([X(result.problem.idx.states(idx1,:));X(result.problem.idx.states(idx2,:))], [X(result.problem.idx.states(idx1+result.problem.model.nDofs,:));X(result.problem.idx.states(idx2+result.problem.model.nDofs,:))]);
    state_r = state(:,1:result.problem.nNodes);
    state_l = state(:,result.problem.nNodes+1:2*result.problem.nNodes);
end

Mexo = zeros(2,result.problem.nNodes);
moments = zeros(6,result.problem.nNodes);
for iNode = 1:result.problem.nNodes
    moments(:,iNode) = gait2dc('Jointmoments', states(:, iNode));
    
    if isa(result.problem.model, 'Gait2dc_HumoAnkle')
        Mexo(1,iNode) = result.problem.model.findExoMoment(states(idx1,iNode), state_r(:,iNode));
        Mexo(2,iNode) = result.problem.model.findExoMoment(states(idx2,iNode), state_l(:,iNode));
    end
end