%======================================================================
%> @file @Collocation_Exo/dynamicConstraints.m
%> @brief Collocation_Exo function to compute dynamic constraint
%> @details
%> Details: Collocation_Exo::dynamicConstraints()
%>
%> @author Eva Dorschky
%> @date November, 2017
%======================================================================

%======================================================================
%> @brief Computes constaint violation demanding dynamic equilibrium
%>
%> @param obj           Collocation_Exo class object
%> @param option        String parsing the demanded output
%> @param X             Double array: State vector containing at least 'states' and 'controls' of
%>                      the model and speed and duration of the periodic movement
%======================================================================
function output = dynamicConstraints(obj,option,X)
%% check input parameter
if ~isfield(obj.idx,'states') || ~isfield(obj.idx,'controls') || ~isfield(obj.idx,'dur') % check whether controls are stored in X
    error('Model states and controls and duration need to be stored in state vector X.')
end
assert(ismember(obj.Euler, {'BE', 'ME'}), 'Only BE and ME discretization is implemented.')

%% compute demanded output
h = X(obj.idx.dur)/obj.nNodes;
nconstraintspernode = obj.model.nConstraints;

idur = obj.idx.dur;

idx1 = find(strcmp(obj.model.states.name, 'ankle_angle_r') ==1,1);
idx2 = find(strcmp(obj.model.states.name, 'ankle_angle_l') ==1,1);

if ~obj.isSymmetric
    error('This only works for symmetric gait cycles for now')
else
%     [state, dstatedq, dstateddq] = findExoState(obj, [X(obj.idx.states(idx1,:));X(obj.idx.states(idx2,:))], [X(obj.idx.states(idx1+obj.model.nDofs,:));X(obj.idx.states(idx2+obj.model.nDofs,:))]);
    [state, dstatedq, dstateddq] = findExoState_atan(obj, [X(obj.idx.states(idx1,:));X(obj.idx.states(idx2,:))], [X(obj.idx.states(idx1+obj.model.nDofs,:));X(obj.idx.states(idx2+obj.model.nDofs,:))]);
    
    state_r = state(:,1:obj.nNodes);
    state_l = state(:,obj.nNodes+1:2*obj.nNodes);
    dstatedq_r = dstatedq(:,1:obj.nNodes);
    dstatedq_l = dstatedq(:,obj.nNodes+1:2*obj.nNodes);
    dstateddq_r = dstateddq(:,1:obj.nNodes);
    dstateddq_l = dstateddq(:,obj.nNodes+1:2*obj.nNodes);
end
% [state_r, dstatedq_r, dstateddq_r] = findExoState(obj, X(obj.idx.states(idx1,:)), X(obj.idx.states(idx1+obj.model.nDofs,:)));
% [state_l, dstatedq_l, dstateddq_l] = findExoState(obj, X(obj.idx.states(idx2,:)), X(obj.idx.states(idx2+obj.model.nDofs,:)));

if strcmp(option,'confun')
    output = zeros(nconstraintspernode*obj.nNodes,1);
    
    % dynamic equations must be zero
    for iNode=1:obj.nNodes
        ic = (1:nconstraintspernode) +  (iNode-1)*nconstraintspernode; %indices of constraints of iNode in c
        x1 = X(obj.idx.states(:,iNode));
        x2 = X(obj.idx.states(:,iNode+1));
        xd =(x2-x1)/h;
        u2 = X(obj.idx.controls(:,iNode+1));
        
        if strcmp(obj.Euler,'BE')
            output(ic) = obj.model.getDynamics(x2,xd,u2, state_r(:,iNode),dstatedq_r(:,iNode),dstateddq_r(:,iNode), state_l(:,iNode),dstatedq_l(:,iNode),dstateddq_l(:,iNode));	% backward Euler discretization
        elseif strcmp(obj.Euler,'ME')
            % we're using u2 instead of (u1+u2)/2 because u is
            % open loop and it makes no difference except u2
            % will converge more easily
            output(ic) = obj.model.getDynamics((x1+x2)/2,xd,u2, state_r(:,iNode),dstatedq_r(:,iNode),dstateddq_r(:,iNode), state_l(:,iNode),dstatedq_l(:,iNode),dstateddq_l(:,iNode));	
        end
    end
elseif strcmp(option,'jacobian')
    output = spalloc(nconstraintspernode*obj.nNodes,length(X),obj.Jnnz);
    
    for iNode = 1:obj.nNodes
        ic = (1:nconstraintspernode) +  (iNode-1)*nconstraintspernode; %indices of constraints of iNode in c
        
        x1 = X(obj.idx.states(:,iNode));
        ix = obj.idx.states(:,iNode);
        x2 = X(obj.idx.states(:,iNode+1));
        ix2 = obj.idx.states(:,iNode+1);
        xd =(x2-x1)/h;
        u2 = X(obj.idx.controls(:,iNode+1));
        iu2 = obj.idx.controls(:,iNode+1);
        
        if strcmp(obj.Euler,'BE')
            [~, dfdx, dfdxdot, dfdu] = obj.model.getDynamics(x2,xd,u2, state_r(:,iNode),dstatedq_r(:,iNode),dstateddq_r(:,iNode), state_l(:,iNode),dstatedq_l(:,iNode),dstateddq_l(:,iNode));	% backward Euler discretization
            output(ic,ix) = -dfdxdot'/h;
            output(ic,ix2) = dfdx' + dfdxdot'/h;
            %output(ic,idur) = dfddur;
        elseif strcmp(obj.Euler,'ME')
            [~, dfdx, dfdxdot, dfdu,dfddur] = obj.model.getDynamics((x1+x2)/2,xd,u2, state_r(:,iNode),dstatedq_r(:,iNode),dstateddq_r(:,iNode), state_l(:,iNode),dstatedq_l(:,iNode),dstateddq_l(:,iNode));	
            output(ic,ix) = dfdx'/2 - dfdxdot'/h;
            output(ic,ix2) = dfdx'/2 + dfdxdot'/h;
            output(ic,idur) = dfddur;
        end
        output(ic,iu2) = dfdu';
        
        % derivative of constraints with respect to duration (because h is duration/N)
        output(ic,obj.idx.dur) = output(ic,obj.idx.dur)-dfdxdot' * (x2-x1) / h^2 / obj.nNodes;
        
    end
else
    error('Unknown option.');
end

% D _ Edit start, commented current lines and added new

% if any(isnan(output))
%     keyboard
% end

if any(isnan(output))
    global BIOROB_NAN_COUNT
    if isempty(BIOROB_NAN_COUNT), BIOROB_NAN_COUNT = 0; end
    BIOROB_NAN_COUNT = BIOROB_NAN_COUNT + 1;
end

end