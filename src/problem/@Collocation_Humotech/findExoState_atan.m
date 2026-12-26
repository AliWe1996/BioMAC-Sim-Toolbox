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

% Time-based controller (2026-11-17): state(1) = normalised torque profile at the node's
% gait-cycle phase (right leg nodes 1..N = 0-50%, left leg nodes N+1..2N = 50-100%),
% independent of the joint angle, so all derivatives are zero.
if isprop(obj.model, 'timeProfile') && ~isempty(obj.model.timeProfile)
    tp = obj.model.timeProfile;
    phase = 100*(1:nNodes)/nNodes;
    state = [timeShape(phase, tp(1), tp(2), tp(3)); zeros(1,nNodes)];
    dstatedq = zeros(2,nNodes); dstateddq = zeros(2,nNodes);
    return
end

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

function s = timeShape(p, pk, rise, fall)
%TIMESHAPE Zhang et al. (2017) / Poggensee & Collins (2021) style profile: zero until
%   onset = pk - rise, smooth cubic rise to 1 at pk, smooth cubic fall to 0 at pk + fall
%   (zero slope at onset, peak and end). p, pk, rise, fall in % of the gait cycle.
s = zeros(size(p));
x = (p - (pk - rise))/rise; i = x > 0 & x <= 1;  s(i) = 3*x(i).^2 - 2*x(i).^3;
x = ((pk + fall) - p)/fall;  j = p > pk & x > 0;  s(j) = 3*x(j).^2 - 2*x(j).^3;
end
