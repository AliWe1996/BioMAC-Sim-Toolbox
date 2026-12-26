
%======================================================================
%> @file @Collocation/dynamicConstraints.m
%> @brief Collocation function to compute dynamic constraint
%> @details
%> Details: Collocation::dynamicConstraints()
%>
%> @author Eva Dorschky
%> @date November, 2017
%======================================================================

%======================================================================
%> @brief Computes constaint violation demanding dynamic equilibrium
%>
%> @param obj           Collocation class object
%> @param option        String parsing the demanded output
%> @param X             Double array: State vector containing at least 'states' and 'controls' of
%>                      the model and speed and duration of the periodic movement
%======================================================================
function output = dynamicConstraintsSurf(obj,option,X)
%% check input parameter
if ~isfield(obj.idx,'states_surf') ||  ~isfield(obj.idx,'dur') % check whether controls are stored in X
    error('Surf states and duration need to be stored in state vector X.')
end

%% compute demanded output
nNodesDur = obj.nNodesDur;
h = X(obj.idx.dur)/(nNodesDur-1);
nconstraintspernode = 6;%obj.model.nConstraints;

if strcmp(option,'confun')
    output = zeros(nconstraintspernode*(nNodesDur-1),1);
    
    % dynamic equations must be zero
    for iNode=1:(nNodesDur-1)
        ic = (1:nconstraintspernode) + (iNode-1)*nconstraintspernode;
        ix = obj.idx.states_surf(:,iNode);
        ix1 = ix(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
        ix2 = obj.idx.states_surf(:,iNode+1);
        ixdot = ix2(strcmp(obj.model.surfboard.states.type,'p_board_dot') | strcmp(obj.model.surfboard.states.type,'R_board_dot'));
        ix2 = ix2(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
        
        x1 = X(ix1);
        x2 = X(ix2);
        xd = (x2-x1)/h;
        xdot = X(ixdot);

        output(ic) = xdot-xd;% backward Euler discretization
    end
elseif strcmp(option,'jacobian')
    output = spalloc(nconstraintspernode*(nNodesDur-1),length(X),obj.Jnnz);
    
    for iNode = 1:(nNodesDur-1)
        ic = (1:nconstraintspernode) +  (iNode-1)*nconstraintspernode; %indices of constraints of iNode in c
        
        ix = obj.idx.states_surf(:,iNode);
        ix1 = ix(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
        ix2 = obj.idx.states_surf(:,iNode+1);
        ixdot = ix2(strcmp(obj.model.surfboard.states.type,'p_board_dot') | strcmp(obj.model.surfboard.states.type,'R_board_dot'));
        ix2 = ix2(strcmp(obj.model.surfboard.states.type,'p_board') | strcmp(obj.model.surfboard.states.type,'R_board'));
       
        x1 = X(ix1);
        x2 = X(ix2);
        xd = (x2-x1)/h;
        xdot = X(ixdot);
        
        output(ic,ix1) = eye(size(ix1,1))/h;
        output(ic,ix2) = - eye(size(ix2,1))/h;
        output(ic,ixdot) = eye(size(ixdot,1));
        %constraints with respect to duration (because h is duration/(N-1))
        output(ic,obj.idx.dur) = 1 * (x2-x1) / h^2 / (nNodesDur-1);    
    end
else
    error('Unknown option.');
end
end
