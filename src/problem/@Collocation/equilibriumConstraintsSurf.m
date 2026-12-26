%======================================================================
%> @file equilibriumConstraints.m
%> @brief Collocation function to compute dynamic constraint for standing
%> @details
%> Details: Collocation::equilibriumConstraints()
%>
%> @author Eva Dorschky
%> @date November, 2017
%======================================================================

%======================================================================
%> @brief Matlab function to compute dynamic constraint for standing
%>
%> @details
%> It ensures equilibrium at node 1.
%>
%> @param obj           Collocation class object
%> @param option        String parsing the demanded output
%> @param X             Double array: State vector containing at least 'states' and 'controls' of
%>                      the model and speed and duration of the periodic movement
%======================================================================
function output = equilibriumConstraintsSurf(obj,option,X)
%% check input parameter
if ~isfield(obj.idx,'states_surf')  % check whether controls are stored in X
    error('Model states and controls need to be stored in state vector X.')
end

%% compute demanded output
nconstraintspernode = 6;%obj.model.nConstraints;

% Get indices
iNode = 1; % always do it for node 1
ix = obj.idx.states_surf(:,iNode);
ixdot = ix(strcmp(obj.model.surfboard.states.type,'p_board_dot') | strcmp(obj.model.surfboard.states.type,'R_board_dot'));

% Get input for dynamics
x = X(ix);
xdot = X(ixdot);
xd = zeros(size(ixdot)); % state derivatives (zero in equilibrium)


if strcmp(option,'confun')

    % dynamic equations must be zero
    output = xd-xdot;

elseif strcmp(option,'jacobian')
    output = spalloc(nconstraintspernode,length(X),obj.Jnnz);

    output(:,ixdot) = -eye(size(ixdot,1));
   
else
    error('Unknown option.');
end
end