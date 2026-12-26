%======================================================================
%> @file weldJointSurfboardConstraint.m
%> @brief Collocation function to compute a weld joint between
%>   rear foot and surfboard
%>
%> @details
%> Function to compute an weld joint between the rear calcaneus and the
%> surfboard
%>
%> @author Ronja Moeser
%> @date May, 2025
%======================================================================

%======================================================================
%> @brief
%> Computes weld joint between rear foot and surfboard
%> 
%>
%> @param  obj           Collocation class object
%> @param  option        String parsing the demanded output: 'objval' or 'gradient'
%>                       (or 'init' for initialization)
%> @param  X             Double array: State vector containing at least 'speed'
%> @retval output        Objective values for input option 'objval' or vector
%>                       with gradient
%======================================================================
function output = weldJointSurfboardConstraint(obj, option, X)

% check input parameter
if ~isfield(obj.idx,'states') % check whether speed is stored in X
    error('Model states are not stored in state vector X.')
end

numNodes = obj.nNodes;
Ncontactpoints = obj.model.nCPs;

nStates_R_board = size(find(strcmp(obj.model.surfboard.states.type, 'R_board')),1);
nStates_p_board = size(find(strcmp(obj.model.surfboard.states.type, 'p_board')),1);
numSurf_states = obj.model.surfboard.nStates;

% Case standing
if isfield(obj.idx, 'dur')
    dur = X(obj.idx.dur);
else
    dur = 0.1;
end

% Indices for jaccobian
idx_q = obj.idx.states(obj.model.extractState('q'), 1:obj.nNodes);

%% define parameters for weld joint
for iNode = 1:numNodes
    % States current Node
    x = X(obj.idx.states(:, iNode));
    x_surf = X(obj.idx.states_surf(:, iNode));

    % Case standing
    if iNode > 1
        x_prev = X(obj.idx.states(:,iNode-1));
        x_surf_prev = X(obj.idx.states_surf(:,iNode-1));
    else
        x_prev = X(obj.idx.states(:,numNodes));
        x_surf_prev = X(obj.idx.states_surf(:,numNodes));
    end

    % indices surfboard states
    if numNodes > 1
        idx_R_board(:,iNode) = find(strcmp(obj.model.surfboard.states.type, 'R_board'))+ numSurf_states*(iNode-1) + obj.model.nStates*(numNodes+1);
        idx_p_board(:,iNode) = find(strcmp(obj.model.surfboard.states.type, 'p_board'))+ numSurf_states*(iNode-1) + obj.model.nStates*(numNodes+1);
    else
        idx_R_board(:,iNode) = find(strcmp(obj.model.surfboard.states.type, 'R_board'))+ numSurf_states*(iNode-1) + obj.model.nStates;
        idx_p_board(:,iNode) = find(strcmp(obj.model.surfboard.states.type, 'p_board'))+ numSurf_states*(iNode-1) + obj.model.nStates;
    end

    

    for i = 1:Ncontactpoints
        % orientation of surfboard
        [R_board_3x3, dR_board_dq, dR_board_dR_board, R_boardT, dR_boardT_dq, dR_boardT_dR_board] = obj.model.getBoardOrientation(x_surf);

        % position of rear calcn on surfboard
        p_board(:, iNode) = x_surf(strcmp('p_board', obj.model.surfboard.states.type));        
        dp_board_dq = zeros(3, obj.model.nDofs);
        dp_board_dp_board = eye(3);

        % get orientation and position of rear calcaneus
        [p_calc(:,iNode), R_calc, dp_calc_dq, dR_calc_dq] = obj.model.getCalcnRear(x);

    end

    % calculate center of surfboard in global coordinates
    [p_center_global(:,iNode), p_calcnRear_surf, dp_center_global_dq, dp_center_global_dR_board, dp_center_global_dp_board] = obj.model.getCenterSurfboard(x, x_surf);


    [p_calc_surf(:,iNode), dp_calc_surf_dq, ...
        dp_local_dpB, dp_local_dRB] = obj.model.getSurfCoordinates(x, x_surf, p_calc(:,iNode), dp_calc_dq);

    %% position of surfboard and rear calcaneus
    % Vector between calcaneus (p_board) and rear calcn
    vec_cc_x(iNode) = p_calc_surf(1,iNode);%p_board(1,iNode) - p_calc(1,iNode); % p_calc_surf instead?
    vec_cc_y(iNode) = p_calc_surf(2,iNode);%;p_board(2,iNode) - p_calc(2,iNode);
    vec_cc_z(iNode) = p_calc_surf(3,iNode);%p_board(3,iNode) - p_calc(3,iNode);

    vec_cc(iNode) = sqrt(vec_cc_x(iNode)^2 + vec_cc_y(iNode)^2 + vec_cc_z(iNode)^2);

    % Derivative
    dp_board_x_dq(iNode,:) = dp_local_dpB(1,:);%dp_board_dq(1,:);
    dp_board_y_dq(iNode,:) = dp_local_dpB(2,:);%dp_board_dq(2,:);
    dp_board_z_dq(iNode,:) = dp_local_dpB(3,:);%dp_board_dq(3,:);

    dp_calc_x_dq(iNode,:) = dp_calc_surf_dq(1,:);%dp_calc_dq(1,:);
    dp_calc_y_dq(iNode,:) = dp_calc_surf_dq(2,:);%dp_calc_dq(2,:);
    dp_calc_z_dq(iNode,:) = dp_calc_surf_dq(3,:);%dp_calc_dq(3,:);

    dvec_cc_x_dq(iNode,:) =  dp_calc_x_dq(iNode,:);%2 * (vec_cc_x(iNode)) .* (dp_board_x_dq(iNode,:) - dp_calc_x_dq(iNode,:));
    dvec_cc_y_dq(iNode,:) =  dp_calc_y_dq(iNode,:);%2 * (vec_cc_y(iNode)) .* (dp_board_y_dq(iNode,:) - dp_calc_y_dq(iNode,:));
    dvec_cc_z_dq(iNode,:) =  dp_calc_z_dq(iNode,:);%2 * (vec_cc_z(iNode)) .* (dp_board_z_dq(iNode,:) - dp_calc_z_dq(iNode,:));

    dvec_cc_dq(iNode,:) = (dvec_cc_x_dq(iNode,:) + dvec_cc_y_dq(iNode,:) + dvec_cc_z_dq(iNode,:)) ./ (2 * vec_cc(iNode));

    dp_board_x_dp_board(iNode,:) = dp_local_dpB(1,:);%dp_board_dp_board(1,:);
    dp_board_y_dp_board(iNode,:) = dp_local_dpB(2,:);%dp_board_dp_board(2,:);
    dp_board_z_dp_board(iNode,:) = dp_local_dpB(3,:);%dp_board_dp_board(3,:);

    dvec_cc_x_dp_board(iNode,:) = dp_board_x_dp_board(iNode,:);%2 * (vec_cc_x(iNode)) .* (dp_board_x_dp_board(iNode,:) );
    dvec_cc_y_dp_board(iNode,:) = dp_board_y_dp_board(iNode,:);%2 * (vec_cc_y(iNode)) .* (dp_board_y_dp_board(iNode,:) );
    dvec_cc_z_dp_board(iNode,:) = dp_board_z_dp_board(iNode,:);%2 * (vec_cc_z(iNode)) .* (dp_board_z_dp_board(iNode,:) );

    dvec_cc_dp_board(iNode,:) = (dvec_cc_x_dp_board(iNode,:) + dvec_cc_y_dp_board(iNode,:) + dvec_cc_z_dp_board(iNode,:)) ./ (2 * vec_cc(iNode));
       
    dvec_cc_x_dR_board(iNode,:) = dp_local_dRB(1,:);%zeros(1,nStates_R_board);
    dvec_cc_y_dR_board(iNode,:) = dp_local_dRB(2,:);%zeros(1,nStates_R_board);
    dvec_cc_z_dR_board(iNode,:) = dp_local_dRB(3,:);%zeros(1,nStates_R_board);

    dvec_cc_dR_board(iNode,:) = (dvec_cc_x_dR_board(iNode,:) + dvec_cc_y_dR_board(iNode,:) + dvec_cc_z_dR_board(iNode,:)) ./ (2 * vec_cc(iNode));


    %% orientation of surfboard and rear calcaneus
    R_calcT = R_calc';
    dR_calcBoard(:,:,iNode) = R_board_3x3 * R_calcT;

    % Derivatives
    for iq = 1:obj.model.nDofs
        dR_board_dq_reshape = reshape(dR_board_dq(:,iq),3, 3)';
        dR_calc_dq_reshape = reshape(dR_calc_dq(:,iq),3, 3); 

        dR_calcBoard_dq(iq,1,1) = dR_board_dq_reshape(1,1) * R_calc(1,1) + dR_board_dq_reshape(1,2) * R_calc(1,2) + dR_board_dq_reshape(1,3) * R_calc(1,3) + R_board_3x3(1,1) * dR_calc_dq_reshape(1,1) + R_board_3x3(1,2) * dR_calc_dq_reshape(2,1) + R_board_3x3(1,3) * dR_calc_dq_reshape(3,1);
        dR_calcBoard_dq(iq,1,2) = dR_board_dq_reshape(1,1) * R_calc(2,1) + dR_board_dq_reshape(1,2) * R_calc(2,2) + dR_board_dq_reshape(1,3) * R_calc(2,3) + R_board_3x3(1,1) * dR_calc_dq_reshape(1,2) + R_board_3x3(1,2) * dR_calc_dq_reshape(2,2) + R_board_3x3(1,3) * dR_calc_dq_reshape(3,2);
        dR_calcBoard_dq(iq,1,3) = dR_board_dq_reshape(1,1) * R_calc(3,1) + dR_board_dq_reshape(1,2) * R_calc(3,2) + dR_board_dq_reshape(1,3) * R_calc(3,3) + R_board_3x3(1,1) * dR_calc_dq_reshape(1,3) + R_board_3x3(1,2) * dR_calc_dq_reshape(2,3) + R_board_3x3(1,3) * dR_calc_dq_reshape(3,3);

        dR_calcBoard_dq(iq,2,1) = dR_board_dq_reshape(2,1) * R_calc(1,1) + dR_board_dq_reshape(2,2) * R_calc(1,2) + dR_board_dq_reshape(2,3) * R_calc(1,3) + R_board_3x3(2,1) * dR_calc_dq_reshape(1,1) + R_board_3x3(2,2) * dR_calc_dq_reshape(2,1) + R_board_3x3(2,3) * dR_calc_dq_reshape(3,1);
        dR_calcBoard_dq(iq,2,2) = dR_board_dq_reshape(2,1) * R_calc(2,1) + dR_board_dq_reshape(2,2) * R_calc(2,2) + dR_board_dq_reshape(2,3) * R_calc(2,3) + R_board_3x3(2,1) * dR_calc_dq_reshape(1,2) + R_board_3x3(2,2) * dR_calc_dq_reshape(2,2) + R_board_3x3(2,3) * dR_calc_dq_reshape(3,2);
        dR_calcBoard_dq(iq,2,3) = dR_board_dq_reshape(2,1) * R_calc(3,1) + dR_board_dq_reshape(2,2) * R_calc(3,2) + dR_board_dq_reshape(2,3) * R_calc(3,3) + R_board_3x3(2,1) * dR_calc_dq_reshape(1,3) + R_board_3x3(2,2) * dR_calc_dq_reshape(2,3) + R_board_3x3(2,3) * dR_calc_dq_reshape(3,3);

        dR_calcBoard_dq(iq,3,1) = dR_board_dq_reshape(3,1) * R_calc(1,1) + dR_board_dq_reshape(3,2) * R_calc(1,2) + dR_board_dq_reshape(3,3) * R_calc(1,3) + R_board_3x3(3,1) * dR_calc_dq_reshape(1,1) + R_board_3x3(3,2) * dR_calc_dq_reshape(2,1) + R_board_3x3(3,3) * dR_calc_dq_reshape(3,1);
        dR_calcBoard_dq(iq,3,2) = dR_board_dq_reshape(3,1) * R_calc(2,1) + dR_board_dq_reshape(3,2) * R_calc(2,2) + dR_board_dq_reshape(3,3) * R_calc(2,3) + R_board_3x3(3,1) * dR_calc_dq_reshape(1,2) + R_board_3x3(3,2) * dR_calc_dq_reshape(2,2) + R_board_3x3(3,3) * dR_calc_dq_reshape(3,2);
        dR_calcBoard_dq(iq,3,3) = dR_board_dq_reshape(3,1) * R_calc(3,1) + dR_board_dq_reshape(3,2) * R_calc(3,2) + dR_board_dq_reshape(3,3) * R_calc(3,3) + R_board_3x3(3,1) * dR_calc_dq_reshape(1,3) + R_board_3x3(3,2) * dR_calc_dq_reshape(2,3) + R_board_3x3(3,3) * dR_calc_dq_reshape(3,3);
    end
    dR_calcBoard_dq_all(:,:,iNode) = reshape(dR_calcBoard_dq(:,:,:), 33,9)';

    for iR = 1:nStates_R_board
        dR_board_dR_board_reshape = reshape(dR_board_dR_board(:,iR),3, 3);

        dR_calcBoard_dR_board(1,1,iR) = dR_board_dR_board_reshape(1,1) * R_calcT(1,1) + dR_board_dR_board_reshape(1,2) * R_calcT(2,1) + dR_board_dR_board_reshape(1,3) * R_calcT(3,1);
        dR_calcBoard_dR_board(2,1,iR) = dR_board_dR_board_reshape(2,1) * R_calcT(1,1) + dR_board_dR_board_reshape(2,2) * R_calcT(2,1) + dR_board_dR_board_reshape(2,3) * R_calcT(3,1);
        dR_calcBoard_dR_board(3,1,iR) = dR_board_dR_board_reshape(3,1) * R_calcT(1,1) + dR_board_dR_board_reshape(3,2) * R_calcT(2,1) + dR_board_dR_board_reshape(3,3) * R_calcT(3,1);
        dR_calcBoard_dR_board(1,2,iR) = dR_board_dR_board_reshape(1,1) * R_calcT(1,2) + dR_board_dR_board_reshape(1,2) * R_calcT(2,2) + dR_board_dR_board_reshape(1,3) * R_calcT(3,2);
        dR_calcBoard_dR_board(2,2,iR) = dR_board_dR_board_reshape(2,1) * R_calcT(1,2) + dR_board_dR_board_reshape(2,2) * R_calcT(2,2) + dR_board_dR_board_reshape(2,3) * R_calcT(3,2);
        dR_calcBoard_dR_board(3,2,iR) = dR_board_dR_board_reshape(3,1) * R_calcT(1,2) + dR_board_dR_board_reshape(3,2) * R_calcT(2,2) + dR_board_dR_board_reshape(3,3) * R_calcT(3,2);
        dR_calcBoard_dR_board(1,3,iR) = dR_board_dR_board_reshape(1,1) * R_calcT(1,3) + dR_board_dR_board_reshape(1,2) * R_calcT(2,3) + dR_board_dR_board_reshape(1,3) * R_calcT(3,3);
        dR_calcBoard_dR_board(2,3,iR) = dR_board_dR_board_reshape(2,1) * R_calcT(1,3) + dR_board_dR_board_reshape(2,2) * R_calcT(2,3) + dR_board_dR_board_reshape(2,3) * R_calcT(3,3);
        dR_calcBoard_dR_board(3,3,iR) = dR_board_dR_board_reshape(3,1) * R_calcT(1,3) + dR_board_dR_board_reshape(3,2) * R_calcT(2,3) + dR_board_dR_board_reshape(3,3) * R_calcT(3,3);

    
    end
    dR_calcBoard_dR_board_all(:,:,iNode) = reshape(dR_calcBoard_dR_board, 9,nStates_R_board);

end

% Constant relative distance and orientation depending on first node
for iNode = 1:numNodes
    dp_cc_sum_x(iNode) = vec_cc_x(iNode) + obj.model.surfboard.center_board_foot(1);
    dp_cc_sum_z(iNode) = vec_cc_z(iNode) - obj.model.surfboard.center_board_foot(3);
    dp_cc_sum_y(iNode) = vec_cc_y(iNode);
    dR_calcBoard_sum(:,:,iNode) = (eye(3) - dR_calcBoard(:,:,iNode));
end



%% Constraints
if strcmp(option,'confun') % objective value
    output = zeros(12, 1);

    % rel. distance between calcn and center position should be constant
    output(1,1) = sum(dp_cc_sum_x(1,:).^2)/obj.nNodes;
    output(11,1) = sum(dp_cc_sum_z(1,:).^2)/obj.nNodes;
    output(12,1) = sum(dp_cc_sum_y(1,:).^2)/obj.nNodes;

    % R_calcn should be similar to R_surfboard
    output(2,1) = (sum(dR_calcBoard_sum(1,1,:).^2))/obj.nNodes;
    output(3,1) = (sum(dR_calcBoard_sum(2,1,:).^2))/obj.nNodes;
    output(4,1) = (sum(dR_calcBoard_sum(3,1,:).^2))/obj.nNodes;
    output(5,1) = (sum(dR_calcBoard_sum(1,2,:).^2))/obj.nNodes;
    output(6,1) = (sum(dR_calcBoard_sum(2,2,:).^2))/obj.nNodes;
    output(7,1) = (sum(dR_calcBoard_sum(3,2,:).^2))/obj.nNodes;
    output(8,1) = (sum(dR_calcBoard_sum(1,3,:).^2))/obj.nNodes;
    output(9,1) = (sum(dR_calcBoard_sum(2,3,:).^2))/obj.nNodes;
    output(10,1) = (sum(dR_calcBoard_sum(3,3,:).^2))/obj.nNodes;


elseif strcmp(option,'jacobian') % gradient_all
    output = zeros(12, size(X,1));

    % derivative for rotation
    for iNode = 1:numNodes
        output(2,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(1,1,iNode)) .*  dR_calcBoard_dq_all(1,:,iNode)) / obj.nNodes;
        output(3,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(2,1,iNode)) .*  dR_calcBoard_dq_all(2,:,iNode)) / obj.nNodes;
        output(4,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(3,1,iNode)) .*  dR_calcBoard_dq_all(3,:,iNode)) / obj.nNodes;
        output(5,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(1,2,iNode)) .*  dR_calcBoard_dq_all(4,:,iNode)) / obj.nNodes;
        output(6,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(2,2,iNode)) .*  dR_calcBoard_dq_all(5,:,iNode)) / obj.nNodes;
        output(7,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(3,2,iNode)) .*  dR_calcBoard_dq_all(6,:,iNode)) / obj.nNodes;
        output(8,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(1,3,iNode)) .*  dR_calcBoard_dq_all(7,:,iNode)) / obj.nNodes;
        output(9,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(2,3,iNode)) .*  dR_calcBoard_dq_all(8,:,iNode)) / obj.nNodes;
        output(10,idx_q(:,iNode)) = (2*(- dR_calcBoard_sum(3,3,iNode)) .*  dR_calcBoard_dq_all(9,:,iNode)) / obj.nNodes;
    end

    for iNode = 1:numNodes
        output(2,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(1,1,iNode)) .*  dR_calcBoard_dR_board_all(1,:,iNode)) / obj.nNodes;
        output(3,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(2,1,iNode)) .*  dR_calcBoard_dR_board_all(2,:,iNode)) / obj.nNodes;
        output(4,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(3,1,iNode)) .*  dR_calcBoard_dR_board_all(3,:,iNode)) / obj.nNodes;
        output(5,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(1,2,iNode)) .*  dR_calcBoard_dR_board_all(4,:,iNode)) / obj.nNodes;
        output(6,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(2,2,iNode)) .*  dR_calcBoard_dR_board_all(5,:,iNode)) / obj.nNodes;
        output(7,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(3,2,iNode)) .*  dR_calcBoard_dR_board_all(6,:,iNode)) / obj.nNodes;
        output(8,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(1,3,iNode)) .*  dR_calcBoard_dR_board_all(7,:,iNode)) / obj.nNodes;
        output(9,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(2,3,iNode)) .*  dR_calcBoard_dR_board_all(8,:,iNode)) / obj.nNodes;
        output(10,idx_R_board(:,iNode)) = (2*(- dR_calcBoard_sum(3,3,iNode)) .*  dR_calcBoard_dR_board_all(9,:,iNode)) / obj.nNodes;
    end


    % derivative for position
    for iNode = 1:numNodes
        output(1,idx_q(:,iNode)) = (2*(dp_cc_sum_x(iNode)) .*  dvec_cc_x_dq(iNode,:)) / obj.nNodes;
        output(1,idx_p_board(:,iNode)) = (2*(dp_cc_sum_x(iNode)) .*  dvec_cc_x_dp_board(iNode,:)) / obj.nNodes;
        output(1,idx_R_board(:,iNode)) = (2*(dp_cc_sum_x(iNode)) .*  dvec_cc_x_dR_board(iNode,:)) / obj.nNodes;

        output(11,idx_q(:,iNode)) = (2*(dp_cc_sum_z(iNode)) .*  dvec_cc_z_dq(iNode,:)) / obj.nNodes;
        output(11,idx_p_board(:,iNode)) = (2*(dp_cc_sum_z(iNode)) .*  dvec_cc_z_dp_board(iNode,:)) / obj.nNodes;
        output(11,idx_R_board(:,iNode)) = (2*(dp_cc_sum_z(iNode)) .*  dvec_cc_z_dR_board(iNode,:)) / obj.nNodes;

         output(12,idx_q(:,iNode)) = (2*(dp_cc_sum_y(iNode)) .*  dvec_cc_y_dq(iNode,:)) / obj.nNodes;
         output(12,idx_p_board(:,iNode)) = (2*(dp_cc_sum_y(iNode)) .*  dvec_cc_y_dp_board(iNode,:)) / obj.nNodes;
         output(12,idx_R_board(:,iNode)) = (2*(dp_cc_sum_y(iNode)) .*  dvec_cc_y_dR_board(iNode,:)) / obj.nNodes;
    end

end


end