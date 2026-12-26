%======================================================================
%> @file dynamicsFirstNodeConstraint.m
%> @brief Collocation function to constrain the first node
%> @details
%> Details: Collocation::dynamicsFirstNodeConstraint()
%>
%> @author Marlies Nitschke
%> @date January, 2022
%======================================================================

%======================================================================
%> @brief Matlab function to constrain the first node
%>
%> @details
%> It ensures the dynamics at the first node:
%> f(x[1], (x[2]-x[1])/h, u[1]) = 0 without the constraints for qdot for
%> the pelvis
%>
%> This constraint can be used when no periodicity constraint is used.
%>
%> @param obj           Collocation class object
%> @param option        String parsing the demanded output
%> @param X             Double array: State vector containing at least 'states' and 'controls' of
%>                      the model and 'duration' of movement
%======================================================================
function output = dynamicsFirstNodeConstraintSurf(obj,option,X)
%% check input parameter
if ~isfield(obj.idx,'states_surf') || ~isfield(obj.idx,'dur')
    error('Surf states and duration need to be stored in state vector X.')
end

%% compute demanded output
nNodesDur = obj.nNodesDur;
h = X(obj.idx.dur)/(nNodesDur-1);
nconstraintspernode = 6;%obj.model.nConstraints;

% Get indices
iNode = 1; % always do it for node 1
ix = obj.idx.states_surf(:,iNode);
ix1 = ix(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
ix2 = obj.idx.states_surf(:,iNode+1);
ixdot = ix(strcmp(obj.model.surfboard.states.type,'p_board_dot') | strcmp(obj.model.surfboard.states.type,'R_board_dot'));
ix2 = ix2(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
        

% Get input for dynamics (forward Euler)
x1 = X(ix1);
x2 = X(ix2);
xd = (x2-x1)/h;
xdot = X(ixdot);

if strcmp(option,'confun')

    output = xdot-xd;

elseif strcmp(option,'jacobian')
    output = spalloc(nconstraintspernode,length(X),obj.Jnnz);

    output(:,ix1) = eye(size(ix1,1))/h;
    output(:,ix2) =  - eye(size(ix2,1))/h;
    output(:,ixdot) = eye(size(ixdot,1));
    output(:,obj.idx.dur) = 1 * (x2-x1) / h^2 / (nNodesDur-1);
    
else
    error('Unknown option.');
end
end