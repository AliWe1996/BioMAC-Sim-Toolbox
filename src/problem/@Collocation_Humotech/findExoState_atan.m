% ======================================================================
%> @file @Collocation_Humotech/findExoState_atan.m
%> @brief Function to compute the exoskeleton activation state using atan transitions
%>
%> @authors Anne Koelewijn, Alexander Weiss
%> @date 2024
% ======================================================================

% ======================================================================
%> @brief Function to compute the exoskeleton activation state using atan transitions
%>
%> @details
%> This function evaluates the exoskeleton activation states and their derivatives
%> based on the current generalized coordinates and velocities. The transitions
%> between states are modeled using the arctangent (atan) function to ensure smooth,
%> continuous changes. 
%>
%> @param   obj         Gait2dc class object
%> @param   q           Double array: Generalized coordinates (Gait2dc.nStates x 1)
%> @param   dq          Double array: Generalized velocities (Gait2dc.nStates x 1)
%>
%> @retval  state       Array: Exoskeleton activation state(s)
%> @retval  dstatedq    Array: Derivative of activation state(s) w.r.t. generalized
%>                       coordinates q
%> @retval  dstateddq   Array: Derivative of activation state(s) w.r.t. generalized
%>                       velocities dq
% ======================================================================

function [state, dstatedq, dstateddq] = findExoState_atan(obj, q, dq)
nNodes = obj.nNodes*2;

% Transition between inactivation and activation
eps = 1e5;

[state, dstatedq, dstateddq, state_dq, dstatedq_ddq] = deal(zeros(2,nNodes));
[state_T, T_dorsi, T_plantar, dorsi, plantar, dplantar_dq, ddorsi_dq] = deal(zeros(1,nNodes));

for iNode = 1:nNodes
    %       f(x) = 1/2 + atan(eps*x)/pi (0 to 1) pi - f(x) for 1 to 0
    %       dfdx = eps/(pi*((eps*x)^2+1))

    % first define velocity state
    state_dq(1,iNode) = 1/2 + 1/pi* atan(eps*dq(iNode));
    state_dq(2,iNode) = 1/2 - 1/pi* atan(eps*dq(iNode));

    dstatedq_ddq(1,iNode) = eps/(pi*((eps*dq(iNode))^2+1));
    dstatedq_ddq(2,iNode) = -eps/(pi*((eps*dq(iNode))^2+1));

    % then define time state
    time1 = 1/2 + 1/pi* atan(eps*(iNode/nNodes-0.1));
    time2 = 1/2 - 1/pi* atan(eps*(iNode/nNodes-0.5));
    state_T(1,iNode) = time1*time2;

    % then define dorsi states
    dorsi(1,iNode) = 1/2 + 1/pi* atan(eps*(q(iNode) - obj.model.P0dorsi(1)));
    ddorsi_dq(1,iNode) =  eps/(pi*((eps*(q(iNode) - obj.model.P0dorsi(1)))^2+1));

    % define time period where state_dq is checked for dorsi
    time3 = 1/2 + 1/pi* atan(eps*(iNode/nNodes-0.5));
    time4 = 1/2 - 1/pi* atan(eps*(iNode/nNodes-0.6));
    T_dorsi(1,iNode) = time3*time4;

    % define time period where plantar may be active
    time5 = 1/2 + 1/pi* atan(eps*(iNode/nNodes-0.5));
    time6 = 1/2 - 1/pi* atan(eps*(iNode/nNodes-0.8));
    T_plantar(1,iNode) = time5*time6;
    plantar(1,iNode) = 1/2 + 1/pi* atan(eps*(q(iNode) - obj.model.P2plantar(1)));
    dplantar_dq(1,iNode) =  eps/(pi*((eps*(q(iNode) - obj.model.P2plantar(1)))^2+1));
end

% combine everything
state(1,:) = dorsi.*state_T+state_dq(1,:).*T_dorsi.*dorsi;
dstatedq(1,:) = ddorsi_dq.*state_dq(1,:).*T_dorsi;
dstateddq(1,:) = dorsi.*dstatedq_ddq(1,:).*state_T;
state(2,:) = T_plantar.*plantar.*state_dq(2,:);
dstatedq(2,:) = T_plantar.*dplantar_dq.*state_dq(2,:);
dstateddq(2,:) = T_plantar.*plantar.*dstatedq_ddq(1,:);
end
