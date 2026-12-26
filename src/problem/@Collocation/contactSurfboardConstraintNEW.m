%======================================================================
%> @file contactSurfboardConstraint.m
%> @brief Collocation function to compute contact between CPs, surfboard
%   and water
%> @details
%> Function to compute an equilibrium between contact forces of CPs and
%> lifting force acting on the underwater area of the surfboard
%>
%> @author Ronja Moeser
%> @date January, 2025
%======================================================================

%======================================================================
%> @brief
%> Computes contact between CPs, surfboard and water
%>
%>
%> @param  obj           Collocation class object
%> @param  option        String parsing the demanded output: 'objval' or 'gradient'
%>                       (or 'init' for initialization)
%> @param  X             Double array: State vector containing at least 'speed'
%> @retval output        Objective values for input option 'objval' or vector
%>                       with gradient
%======================================================================
function output = contactSurfboardConstraintNEW(obj, option, X)


% check input parameter
if ~isfield(obj.idx,'states') % check whether speed is stored in X
    error('Model states are not stored in state vector X.')
end

numNodes = obj.nNodes;
Ncontactpoints = obj.model.nCPs;

noForce = 1;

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
if numNodes > 1
    idx_q = obj.idx.states(obj.model.extractState('q'), 1:obj.nNodes+1);
    idxFxCP_global = obj.idx.states(obj.model.extractState('Fx'), 1:obj.nNodes+1);
    idxFyCP_global = obj.idx.states(obj.model.extractState('Fy'), 1:obj.nNodes+1);
    idxFzCP_global = obj.idx.states(obj.model.extractState('Fz'), 1:obj.nNodes+1);
    idxCPx_global = obj.idx.states(obj.model.extractState('xc'), 1:obj.nNodes+1);
    idxCPy_global = obj.idx.states(obj.model.extractState('yc'), 1:obj.nNodes+1);
    idxCPz_global = obj.idx.states(obj.model.extractState('zc'), 1:obj.nNodes+1);

    idx_R_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'R_board'), 1:obj.nNodes+1);
    idx_p_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'p_board'), 1:obj.nNodes+1);

    idx_dR_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'R_board_dot'), 1:obj.nNodes+1);
    idx_dp_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'p_board_dot'), 1:obj.nNodes+1);

    idxCP_global = zeros(Ncontactpoints, numNodes+1);

else
    idx_q = obj.idx.states(obj.model.extractState('q'), 1:obj.nNodes);
    idxFxCP_global = obj.idx.states(obj.model.extractState('Fx'), 1:obj.nNodes);
    idxFyCP_global = obj.idx.states(obj.model.extractState('Fy'), 1:obj.nNodes);
    idxFzCP_global = obj.idx.states(obj.model.extractState('Fz'), 1:obj.nNodes);
    idxCPx_global = obj.idx.states(obj.model.extractState('xc'), 1:obj.nNodes);
    idxCPy_global = obj.idx.states(obj.model.extractState('yc'), 1:obj.nNodes);
    idxCPz_global = obj.idx.states(obj.model.extractState('zc'), 1:obj.nNodes);

    idx_R_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'R_board'), 1:obj.nNodes);
    idx_p_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'p_board'), 1:obj.nNodes);

    idx_dR_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'R_board_dot'), 1:obj.nNodes);
    idx_dp_board = obj.idx.states_surf(strcmp(obj.model.surfboard.states.type, 'p_board_dot'), 1:obj.nNodes);

    idxCP_global = zeros(Ncontactpoints, numNodes);
end

for i=1:Ncontactpoints
    idxCP_global(6*(i-1)+1,:) = idxFxCP_global(i,:);
    idxCP_global(6*(i-1)+2,:) = idxFyCP_global(i,:);
    idxCP_global(6*(i-1)+3,:) = idxFzCP_global(i,:);
    idxCP_global(6*(i-1)+4,:) = idxCPx_global(i,:);
    idxCP_global(6*(i-1)+5,:) = idxCPy_global(i,:);
    idxCP_global(6*(i-1)+6,:) = idxCPz_global(i,:);
end

% bodyweight of the surfer
bodyweight = obj.model.bodymass * 9.81;%-obj.model.gravity(2);
board_weight = obj.model.surfboard.boardParameters.mass * 9.81;%* -obj.model.gravity(2);

% Parameter for penetration-based ground contact model
k = 100 * bodyweight;   % stiffness [m^(-1)]    so e     % TODO: maybe * (bodyweight + board_weight)
b_damp = 1; %Higher makes it more bouncy         % damping constant [s m^(-1)]
yc0 = 1e-2;  %1           % transition region [m] between contact and no contact
mue_k = 0.5;              % kinetic friction coefficient
xc0_dot = 5e-1;         % small velocitiy parameter [m s^(-1)]
zc0_dot = 5e-1;         % small velocitiy parameter [m s^(-1)]

%% calculation of forces between CPs, surfboard and water
for iNode = 1:numNodes
    % States current Node
    x = X(obj.idx.states(:, iNode));
    x_surf = X(obj.idx.states_surf(:, iNode));

    t_dur = dur/(numNodes); % vllt nicht -1
    t_dur_ddur = -dur^2/(numNodes);

    % Case standing
    if numNodes > 1
        x2 = X(obj.idx.states(:, iNode+1));
        x2_surf = X(obj.idx.states_surf(:,iNode+1));

        x_prev = X(obj.idx.states(:,iNode+1));
        x_surf_prev = X(obj.idx.states_surf(:,iNode+1));
    else
        x2 = X(obj.idx.states(:, numNodes));
        x2_surf = X(obj.idx.states_surf(:,numNodes));

        x_prev = X(obj.idx.states(:,numNodes));
        x_surf_prev = X(obj.idx.states_surf(:,numNodes));
    end

    xd = (x2-x) / t_dur;
    xd_surf = (x2_surf-x_surf) / t_dur;


    % Translational velocity of board origin
    dp_board = x_surf(find(strcmp(obj.model.surfboard.states.type, 'p_board_dot')));
    dR_board = x_surf(find(strcmp(obj.model.surfboard.states.type, 'R_board_dot')));

    xd_board = dp_board(1);
    yd_board = dp_board(2);
    zd_board = dp_board(3);

    yd_board_cur(iNode) = yd_board;

    for i = 1:Ncontactpoints
        % Indices for force (Fx, Fy, Fz) at CP
        idxFxCP(i, iNode) = obj.model.idxForward(i+1) - 3;
        idxFyCP(i, iNode) = obj.model.idxUpward(i+1) - 3;
        idxFzCP(i, iNode) = obj.model.idxSideward(i+1) - 3;
        % Indices for force at CP (xc, yc, zc)
        idxCPx(i, iNode) = obj.model.idxForward(i+1);
        idxCPy(i, iNode) = obj.model.idxUpward(i+1);
        idxCPz(i, iNode) = obj.model.idxSideward(i+1);

        % forces at CPs
        FxCP(i,iNode) = x(idxFxCP(i, iNode));
        FyCP(i,iNode) = x(idxFyCP(i, iNode));
        FzCP(i,iNode) = x(idxFzCP(i, iNode));
        % position of CPs
        xc_CP(i,iNode) = x(idxCPx(i, iNode));
        yc_CP(i,iNode) = x(idxCPy(i, iNode));
        zc_CP(i,iNode) = x(idxCPz(i, iNode));
        % derivatvie position of CPs
        xdc_CP(i,iNode) = xd(idxCPx(i, iNode));
        ydc_CP(i,iNode) = xd(idxCPy(i, iNode));
        zdc_CP(i,iNode) = xd(idxCPz(i, iNode));

        %dxc_CP(i,iNode) =
        % % previous position of CPs
        xc_prev(i,iNode) = x_prev(idxCPx(i, iNode));
        yc_prev(i,iNode) = x_prev(idxCPy(i, iNode));
        zc_prev(i,iNode) = x_prev(idxCPz(i, iNode));


        % orientation of surfboard
        [R_board_3x3, dR_board_dq , dR_board_dR_board, ~ , ~ , ~] = obj.model.getBoardOrientation(x_surf);

        % MAYBE ADD CP positions depending on foot pos and orientation?

        xc(i,iNode) = xc_CP(i,iNode);
        yc(i,iNode) = yc_CP(i,iNode);
        zc(i,iNode) = zc_CP(i,iNode);

        dxcdq(i,:) = [1,0,0];%ones(size(xc,1), 1);%obj.model.nDofs);
        dycdq(i,:) = [0,1,0];%ones(size(yc,1), 1);%obj.model.nDofs);
        dzcdq(i,:) = [0,0,1];%one,s(size(xc,1), 1);%obj.model.nDofs);

        xc_prev(i,iNode) = xc_prev(i,iNode);
        yc_prev(i,iNode) = yc_prev(i,iNode);
        zc_prev(i,iNode) = zc_prev(i,iNode);

        dxcdq_prev(i,1) = 0;%zeros(size(xc_prev,1), 1);%obj.model.nDofs);
        dycdq_prev(i,1) = 0;%zeros(size(yc_prev,1), 1);%obj.model.nDofs);
        dzcdq_prev(i,1) = 0;%zeros(size(zc_prev,1), 1);%obj.model.nDofs);

        % rotation of position of CPs in surf coordinates
        % x,y,z in Surf;
        % dx,y,z/dpBoard
        % dx,y,z/dRBoard

        [p_CP_surf, dp_CP_surf_dq, ...
            dp_local_dpB, ...
            dp_local_dRB] = obj.model.getSurfCoordinates(x, x_surf, [xc(i, iNode); yc(i, iNode); zc(i, iNode)], [dxcdq(i,:); dycdq(i,:); dzcdq(i,:)]);
        [p_CP_surf_prev, dp_CP_surf_prev_dq, ...
            dp_local_prev_dpB,...
            dp_local_prev_dRB] = obj.model.getSurfCoordinates(x_prev, x_surf_prev, [xc_prev(i, iNode); yc_prev(i, iNode); zc_prev(i, iNode)], [dxcdq_prev(i,:); dycdq_prev(i,:); dzcdq_prev(i,:)]);


        % position of CPs with calculated surf coodinates
        %% SURF COS

        %x,y,c
        xc_surf(i, iNode) = p_CP_surf(1);
        yc_surf(i, iNode) = p_CP_surf(2);
        zc_surf(i, iNode) = p_CP_surf(3);
        % dx/dq, dy/dq, dz/dq
        dxc_surf_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_dq(1,:);
        dyc_surf_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_dq(2,:);
        dzc_surf_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_dq(3,:);

        %dx/dp, dy/dp, dz/dp
        dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dpB(1,:);
        dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dpB(2,:);
        dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dpB(3,:);

        dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dRB(1,:);
        dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dRB(2,:);
        dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_dRB(3,:);


        % previous position of CPs with calculated surf coodinates
        xc_surf_prev(i, iNode) = p_CP_surf_prev(1);
        yc_surf_prev(i, iNode) = p_CP_surf_prev(2);
        zc_surf_prev(i, iNode) = p_CP_surf_prev(3);

        dxc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_prev_dq(1,:); % zeros(1,obj.model.nDofs); %
        dyc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_prev_dq(2,:); % zeros(1,obj.model.nDofs); %
        dzc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:) = dp_CP_surf_prev_dq(3,:); % zeros(1,obj.model.nDofs); %

        dxc_surf_prev_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dpB(1,:);
        dyc_surf_prev_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dpB(2,:);
        dzc_surf_prev_dp_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dpB(3,:);

        dxc_surf_prev_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dRB(1,:);
        dyc_surf_prev_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dRB(2,:);
        dzc_surf_prev_dR_board(i+Ncontactpoints*(iNode-1),:) = dp_local_prev_dRB(3,:);

        %% calculate force between CPs and surfboard in surf coordinates
        % f4: y-direction
        % f5: x-direction
        % f6: z-direction


        % Deformation derivatives
        d_CP = 0.5 * (sqrt(yc_surf(i, iNode).^2 + yc0^2) - yc_surf(i, iNode));
        d_CP_dq = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dyc_surf_dq(i+Ncontactpoints*(iNode-1),:);
        d_CP_d_dur = 0;
        d_CP_cur(i,iNode) = d_CP;

        d_CP_dp_board(1,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),:);
        d_CP_dp_board(2,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),:);
        d_CP_dp_board(3,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),:);

        d_CP_dR_board(1,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),:);
        d_CP_dR_board(2,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),:);
        d_CP_dR_board(3,:) = 0.5 * ((yc_surf(i,iNode) / sqrt(yc_surf(i,iNode)^2 + yc0^2)) - 1) * dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),:);


        % DU BIST DAS PROBLEM vielleicht

        %% x_dot and derivatives
        y_dot = ydc_CP(i,iNode) - (yd_board + dR_board(3)*p_CP_surf(1) - dR_board(1)*p_CP_surf(3));

        y_prev_dot_dq = 1/t_dur;

        y_dot_dCP(1,1) = - dR_board(3)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),1) + dR_board(1)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),1);
        y_dot_dCP(1,2) = - 1/t_dur - dR_board(3)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),2) + dR_board(1)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),2);
        y_dot_dCP(1,3) = - dR_board(3)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),3) + dR_board(1)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),3);

        y_dot_dp_board(1,:) = - dR_board(3)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),1) + dR_board(1)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),1);  
        y_dot_dp_board(2,:) = - dR_board(3)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),2) + dR_board(1)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),2);   
        y_dot_dp_board(3,:) = - dR_board(3)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),3) + dR_board(1)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),3);   

        y_dot_dp_board_prev(1:3) = 0;
        dy_dot_dp_board(i,iNode) = -1;

       
        y_dot_dR_board(1,:) = - dR_board(3)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),1) +  dR_board(1)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),1); 
        y_dot_dR_board(2,:) = - dR_board(3)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),2) +  dR_board(1)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),2); 
        y_dot_dR_board(3,:) = - dR_board(3)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),3) +  dR_board(1)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),3); 
        
        y_dot_dR_board_prev = 0;

        dy_dot_dR_board_x(i,iNode) = p_CP_surf(3)*1;
        dy_dot_dR_board_y(i,iNode) = 0;
        dy_dot_dR_board_z(i,iNode) = -p_CP_surf(1)*1;

        y_dot_ddur = (ydc_CP(i,iNode)) * t_dur / t_dur_ddur;
        y_dot_cur(iNode,i) = y_dot;


        %% x_dot and derivatives
        x_dot(i,iNode) = xdc_CP(i,iNode) - (xd_board + dR_board(2)*p_CP_surf(3) - dR_board(3)*p_CP_surf(2));

        x_dot_dq = 0;
        x_prev_dot_dq =  0;

        x_dot_dCP(1,1) = - 1/t_dur + dR_board(3)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),1) - dR_board(2)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),1);
        x_dot_dCP(1,2) = dR_board(3)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),2) - dR_board(2)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),2);
        x_dot_dCP(1,3) = dR_board(3)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),3) - dR_board(2)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),3);

        % x_dot_dCP(1,:) = -1/t_dur;
        % x_dot_dCP(2,:) = dR_board(3)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),:);
        % x_dot_dCP(3,:) = -dR_board(2)*dzc_surf_dq(i+Ncontactpoints*(iNode-1),:);

        x_dot_prev_dCP(1,1) = 1/t_dur;
        x_dot_prev_dCP(1,2) = 0;%dR_board(3)*dyc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:);
        x_dot_prev_dCP(1,3) = 0;%-dR_board(2)*dzc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:);
        
        
        x_dot_dp_board(1,:) = dR_board(3)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),1) - dR_board(2)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),1); 
        x_dot_dp_board(2,:) = dR_board(3)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),2) - dR_board(2)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),2);%dR_board(3)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),2);     
        x_dot_dp_board(3,:) = dR_board(3)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),3) - dR_board(2)*dzc_surf_dp_board(i+Ncontactpoints*(iNode-1),3);
       
        % 
        x_dot_dR_board(2,:) = dR_board(3)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),2) - dR_board(2)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),2); 
        x_dot_dR_board(1,:) = dR_board(3)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),1) - dR_board(2)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),1); 
        x_dot_dR_board(3,:) = dR_board(3)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),3) - dR_board(2)*dzc_surf_dR_board(i+Ncontactpoints*(iNode-1),3); 

        x_dot_dp_board_prev(1:3) = 0;
        dx_dot_dp_board(i,iNode) = -1;

        %x_dot_dR_board = 0;
        x_dot_dR_board_prev = 0;

        dx_dot_dR_board_x(i,iNode) = 0;
        dx_dot_dR_board_y(i,iNode) = -p_CP_surf(3)*1;
        dx_dot_dR_board_z(i,iNode) = p_CP_surf(2)*1;

        x_dot_ddur = (xdc_CP(i,iNode)) * t_dur / t_dur_ddur;
        x_dot_cur(iNode,i) = x_dot(i,iNode);

        x_dot_term(i,iNode) = x_dot(i,iNode) / (sqrt(x_dot(i,iNode)^2 + xc0_dot^2));
        x_dot_term_outer(i,iNode) = (xc0_dot^2)/((x_dot(i,iNode)^2 + xc0_dot^2)^(3/2));

        %% z_dot and derivatives
        z_dot(i,iNode) = zdc_CP(i,iNode) - (zd_board + dR_board(1)*p_CP_surf(2) - dR_board(2)*p_CP_surf(1));

        z_dot_dq = 0;
        z_prev_dot_dq =  0;

        z_dot_dCP(1,1) = dR_board(2)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),1) - dR_board(1)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),1);
        z_dot_dCP(1,2) = dR_board(2)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),2) - dR_board(1)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),2);
        z_dot_dCP(1,3) = - 1/t_dur + dR_board(2)*dxc_surf_dq(i+Ncontactpoints*(iNode-1),3) - dR_board(1)*dyc_surf_dq(i+Ncontactpoints*(iNode-1),3);

        z_dot_prev_dCP(1,3) = 1/t_dur;
        z_dot_prev_dCP(1,2) = 0;%-dR_board(1)*dyc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:);
        z_dot_prev_dCP(1,1) = 0;%dR_board(2)*dxc_surf_prev_dq(i+Ncontactpoints*(iNode-1),:);


        z_dot_dp_board(1,:) = dR_board(2)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),1) - dR_board(1)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),1); 
        z_dot_dp_board(2,:) = dR_board(2)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),2) - dR_board(1)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),2);%dR_board(3)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),2);     
        z_dot_dp_board(3,:) = dR_board(2)*dxc_surf_dp_board(i+Ncontactpoints*(iNode-1),3) - dR_board(1)*dyc_surf_dp_board(i+Ncontactpoints*(iNode-1),3);
       
        z_dot_dR_board(2,:) = dR_board(2)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),2) - dR_board(1)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),2); 
        z_dot_dR_board(1,:) = dR_board(2)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),1) - dR_board(1)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),1); 
        z_dot_dR_board(3,:) = dR_board(2)*dxc_surf_dR_board(i+Ncontactpoints*(iNode-1),3) - dR_board(1)*dyc_surf_dR_board(i+Ncontactpoints*(iNode-1),3);

        z_dot_dp_board_prev(1:3) = 0;
        dz_dot_dp_board(i,iNode) = -1;

        
        z_dot_dR_board_prev = 0;

        dz_dot_dR_board_x(i,iNode) = -p_CP_surf(2)*1;
        dz_dot_dR_board_y(i,iNode) = p_CP_surf(1)*1;
        dz_dot_dR_board_z(i,iNode) = 0;

        z_dot_ddur = (zdc_CP(i,iNode)) * t_dur / t_dur_ddur;
        z_dot_cur(iNode,i) = z_dot(i,iNode) ;

        z_dot_term(i,iNode) = z_dot(i,iNode) / (sqrt(z_dot(i,iNode)^2 + zc0_dot^2));
        z_dot_term_outer(i,iNode) = (zc0_dot^2)/((z_dot(i,iNode)^2 + zc0_dot^2)^(3/2));


        f4_surf(i, iNode) =  k * d_CP_cur(i,iNode) * (1 - b_damp*y_dot) / (bodyweight+board_weight);
        f5_surf(i, iNode) = -mue_k * f4_surf(i, iNode) .* x_dot_term(i,iNode);
        f6_surf(i, iNode) = -mue_k * f4_surf(i, iNode) .* z_dot_term(i,iNode);

        % Eigentlich dCP
        %% dFy/dCP dFy/dpB dFy/dRb
        df4_surf_dq(i+Ncontactpoints*(iNode-1),:) = 0;
        df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = (k * d_CP_dR_board(2,:)' .* (1 - b_damp .* y_dot) - k * b_damp * d_CP * y_dot_dR_board)/ (bodyweight+board_weight);
        df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = (k * d_CP_dp_board(2,:)' .* (1 - b_damp .* y_dot) - k * b_damp * d_CP * y_dot_dp_board)/ (bodyweight+board_weight);

        %% dFy/ddRb
        df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),1) = - k * d_CP_cur(i,iNode) * b_damp .* dy_dot_dR_board_x(i,iNode) / (bodyweight+board_weight);
        df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),2) = - k * d_CP_cur(i,iNode) * b_damp .* dy_dot_dR_board_y(i,iNode) / (bodyweight+board_weight);
        df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),3) = - k * d_CP_cur(i,iNode) * b_damp .* dy_dot_dR_board_z(i,iNode) / (bodyweight+board_weight);

        %% dFy/ddpb
        df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),2) = - dy_dot_dp_board(i,iNode) * k * b_damp * d_CP_cur(i,iNode) / (bodyweight+board_weight);
        df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),1) = 0;
        df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),3) = 0;

        %% dFy/ddur
        df4_surf_ddur(i,iNode) = -(k * d_CP * b_damp * y_dot_ddur)/ (bodyweight+board_weight);
        
        %% dFy(i-1)/dCP dFy(i-1)/dpB dFy(i-1)/dRb dFy(i-1)/ddur
        df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0;
        df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = 0;
        df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = 0;
        df4_surf_ddur_prev(i,iNode) = 0;


        %% dFx/dCP dFx/dpB dFx/dRb
        df5_surf_dq(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dq(i+Ncontactpoints*(iNode-1),:) .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dq .* f4_surf(i, iNode));
        df5_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:)' .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dR_board .* f4_surf(i, iNode));
        df5_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:)' .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dp_board .* f4_surf(i, iNode));
       
        %% dFx/ddRb
        df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),1) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),1) .* x_dot_term(i,iNode) + f4_surf(i, iNode) .* x_dot_term_outer(i,iNode) .* dx_dot_dR_board_x(i,iNode));
        df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),2) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),2) .* x_dot_term(i,iNode) + f4_surf(i, iNode) .* x_dot_term_outer(i,iNode) .* dx_dot_dR_board_y(i,iNode));
        df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),3) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),3) .* x_dot_term(i,iNode) + f4_surf(i, iNode) .* x_dot_term_outer(i,iNode) .* dx_dot_dR_board_z(i,iNode));

        %% dFx/ddpb
        df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),1) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),1) .* x_dot_term(i,iNode) + f4_surf(i, iNode) * x_dot_term_outer(i,iNode) .* dx_dot_dp_board(i,iNode));
        df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),2) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),2) .* x_dot_term(i,iNode));% - mue_k * f4_surf(i, iNode) * x_dot_term_outer(i,iNode) .* dx_dot_dp_board(i,iNode) / (bodyweight+board_weight);
        df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),3) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),3) .* x_dot_term(i,iNode));% - mue_k * f4_surf(i, iNode) * x_dot_term_outer(i,iNode) .* dx_dot_dp_board(i,iNode) / (bodyweight+board_weight);

        %% dFx/ddur
        df5_surf_ddur(i,iNode) = -mue_k * (df4_surf_ddur(i,iNode) .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_ddur .* f4_surf(i, iNode));
        
         %% dFx(i-1)/dCP dFx(i-1)/dpB dFx(i-1)/dRb dFx(i-1)/ddur
        df5_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0;%-mue_k * (df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dq_prev .* f4_surf(i, iNode));
        df5_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dR_board_prev .* f4_surf(i, iNode));
        df5_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) .* x_dot_term(i,iNode) + x_dot_term_outer(i,iNode) .* x_dot_dp_board_prev .* f4_surf(i, iNode));
        df5_surf_ddur_prev(i,iNode) = 0;
       

        %% dFz/dCP dFz/dpB dFz/dRb
        df6_surf_dq(i+Ncontactpoints*(iNode-1),:) = 0;%-mue_k * (df4_surf_dq(i+Ncontactpoints*(iNode-1),:) .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dq .* f4_surf(i, iNode));
        df6_surf_dR_board(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:)' .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dR_board .* f4_surf(i, iNode));
        df6_surf_dp_board(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:)' .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dp_board .* f4_surf(i, iNode));
       
         %% dFz/ddRb
        df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),1) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),1) .* z_dot_term(i,iNode) + f4_surf(i, iNode) .* z_dot_term_outer(i,iNode) .* dz_dot_dR_board_x(i,iNode));
        df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),2) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),2) .* z_dot_term(i,iNode) + f4_surf(i, iNode) .* z_dot_term_outer(i,iNode) .* dz_dot_dR_board_y(i,iNode));
        df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),3) = -mue_k * (df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),3) .* z_dot_term(i,iNode) + f4_surf(i, iNode) .* z_dot_term_outer(i,iNode) .* dz_dot_dR_board_z(i,iNode));

        %% dFz/ddpb
        df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),3) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),3) .* z_dot_term(i,iNode) + f4_surf(i, iNode) * z_dot_term_outer(i,iNode) .* dz_dot_dp_board(i,iNode));
        df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),2) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),2) .* z_dot_term(i,iNode));% - mue_k * f4_surf(i, iNode) * x_dot_term_outer(i,iNode) .* dx_dot_dp_board(i,iNode) / (bodyweight+board_weight);
        df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),1) = -mue_k * (df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),1) .* z_dot_term(i,iNode));% - mue_k * f4_surf(i, iNode) * x_dot_term_outer(i,iNode) .* dx_dot_dp_board(i,iNode) / (bodyweight+board_weight);

        %% dFz/ddur
        df6_surf_ddur(i,iNode) = -mue_k * (df4_surf_ddur(i,iNode) .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_ddur .* f4_surf(i, iNode));
      
        %% dFz(i-1)/dCP dFz(i-1)/dpB dFz(i-1)/dRb dFz(i-1)/ddur
        df6_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0;%-mue_k * (df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dq_prev .* f4_surf(i, iNode));
        df6_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dR_board_prev .* f4_surf(i, iNode));
        df6_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = -mue_k * (df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) .* z_dot_term(i,iNode) + z_dot_term_outer(i,iNode) .* z_dot_dp_board_prev(3) .* f4_surf(i, iNode));
        df6_surf_ddur_prev(i,iNode) = 0;


        %dFxyz/dCPxyz  
        df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 1:3) = (k * d_CP_dq - k * d_CP_cur(i,iNode) * b_damp .* y_dot_dCP(1,:) - k * d_CP_dq * b_damp .* y_dot) / (bodyweight+board_weight);
      %  df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 2) = y_dot_dCP(2,:);%-(1/t_dur);%.* (1 - b_damp .* y_dot) + (1/t_dur) * k * d_CP_cur(i,iNode) * b_damp) / (bodyweight+board_weight);
      %  df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 3) = y_dot_dCP(3,:);%-k * d_CP_cur(i,iNode) * b_damp .* y_dot_dCP(3,:) / (bodyweight+board_weight);
        df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), 1:3) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 1:3) .* x_dot_term(i,iNode) + x_dot_dCP(1,:) * x_dot_term_outer(i,iNode) * f4_surf(i, iNode));
        % df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), 2) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 2) .* x_dot_term(i,iNode) + x_dot_dCP(2,:) * x_dot_term_outer(i,iNode) * f4_surf(i, iNode));
        % df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), 3) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 3) .* x_dot_term(i,iNode) + x_dot_dCP(3,:) * x_dot_term_outer(i,iNode) * f4_surf(i, iNode));
        df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), 1:3) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 1:3) .* z_dot_term(i,iNode) + z_dot_dCP(1,:) * z_dot_term_outer(i,iNode) * f4_surf(i, iNode));
     %   df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), 2) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 2) .* z_dot_term(i,iNode) + z_dot_dCP(2,:) * z_dot_term_outer(i,iNode) * f4_surf(i, iNode));
     %   df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), 3) = -mue_k * (df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), 3) .* z_dot_term(i,iNode) + z_dot_dCP(3,:) * z_dot_term_outer(i,iNode) * f4_surf(i, iNode));
       

        %dFxyz(i-1)/dCPxyz
        
        df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 2) = -y_prev_dot_dq * k * d_CP_cur(i,iNode) * b_damp / (bodyweight+board_weight);
        df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 3) = 0;
        df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1) * x_dot_term(i,iNode) + x_dot_prev_dCP(1,1) .* x_dot_term_outer(i,iNode) .* f4_surf(i, iNode));
        df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 2) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 2) * x_dot_term(i,iNode) + x_dot_prev_dCP(1,2) .* x_dot_term_outer(i,iNode) .* f4_surf(i, iNode));
        df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 3) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 3) * x_dot_term(i,iNode) + x_dot_prev_dCP(1,3) .* x_dot_term_outer(i,iNode) .* f4_surf(i, iNode));        
        df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1:3) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1:3) * z_dot_term(i,iNode) + z_dot_prev_dCP(1,1:3) .* z_dot_term_outer(i,iNode) .* f4_surf(i, iNode));
      %  df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 2) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 2) * z_dot_term(i,iNode) + z_dot_prev_dCP(2,:) .* z_dot_term_outer(i,iNode) .* f4_surf(i, iNode));
      %  df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1) = -mue_k * (df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), 1) * z_dot_term(i,iNode) + z_dot_prev_dCP(1,:) .* z_dot_term_outer(i,iNode) .* f4_surf(i, iNode));        
        


        % % % %% global coordinates of f4, f5, f6
        fBoard_global = R_board_3x3 * [f5_surf(i, iNode); f4_surf(i, iNode); f6_surf(i, iNode)];
        
        f5_global(i, iNode) = fBoard_global(1) ;  % FxfBoard_global(1);%
        f4_global(i, iNode) = fBoard_global(2) ;  % FyfBoard_global(2);%
        f6_global(i, iNode) = fBoard_global(3) ;  % FzfBoard_global(3);%

        df5_global_dq(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(1,1) * df5_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,2) * df4_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,3) * df6_surf_dq(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dq(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(2,1) * df5_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,2) * df4_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,3) * df6_surf_dq(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dq(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(3,1) * df5_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,2) * df4_surf_dq(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,3) * df6_surf_dq(i+Ncontactpoints*(iNode-1),:) ;

        df5_global_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(1,1) * df5_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,2) * df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,3) * df6_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(2,1) * df5_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,2) * df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,3) * df6_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dq_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(3,1) * df5_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,2) * df4_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,3) * df6_surf_dq_prev(i+Ncontactpoints*(iNode-1),:) ;

        df5_global_ddur(i, iNode) = 0 + R_board_3x3(1,1) * df5_surf_ddur(i,iNode) + 0 + R_board_3x3(1,2) * df4_surf_ddur(i,iNode) + 0 + R_board_3x3(1,3) * df6_surf_ddur(i,iNode) ;
        df4_global_ddur(i, iNode) = 0 + R_board_3x3(2,1) * df5_surf_ddur(i,iNode) + 0 + R_board_3x3(2,2) * df4_surf_ddur(i,iNode) + 0 + R_board_3x3(2,3) * df6_surf_ddur(i,iNode) ;
        df6_global_ddur(i, iNode) = 0 + R_board_3x3(3,1) * df5_surf_ddur(i,iNode) + 0 + R_board_3x3(3,2) * df4_surf_ddur(i,iNode) + 0 + R_board_3x3(3,3) * df6_surf_ddur(i,iNode) ;

        df5_global_dR_board(i+Ncontactpoints*(iNode-1),:) = dR_board_dR_board(1,:) .* f5_surf(i,iNode) + R_board_3x3(1,1) * df5_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(4,:) .* f4_surf(i,iNode) + R_board_3x3(1,2) * df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(7,:) .* f6_surf(i,iNode) + R_board_3x3(1,3) * df6_surf_dR_board(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dR_board(i+Ncontactpoints*(iNode-1),:) = dR_board_dR_board(2,:) .* f5_surf(i,iNode) + R_board_3x3(2,1) * df5_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(5,:) .* f4_surf(i,iNode) + R_board_3x3(2,2) * df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(8,:) .* f6_surf(i,iNode) + R_board_3x3(2,3) * df6_surf_dR_board(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dR_board(i+Ncontactpoints*(iNode-1),:) = dR_board_dR_board(3,:) .* f5_surf(i,iNode) + R_board_3x3(3,1) * df5_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(6,:) .* f4_surf(i,iNode) + R_board_3x3(3,2) * df4_surf_dR_board(i+Ncontactpoints*(iNode-1),:) + dR_board_dR_board(9,:) .* f6_surf(i,iNode) + R_board_3x3(3,3) * df6_surf_dR_board(i+Ncontactpoints*(iNode-1),:) ;

        
        df5_global_dR_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(1,1) * df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,2) * df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,3) * df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dR_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(2,1) * df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,2) * df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,3) * df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dR_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(3,1) * df5_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,2) * df4_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,3) * df6_surf_dR_dboard(i+Ncontactpoints*(iNode-1),:) ;


        df5_global_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(1,1) * df5_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,2) * df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,3) * df6_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(2,1) * df5_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,2) * df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,3) * df6_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dR_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(3,1) * df5_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,2) * df4_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,3) * df6_surf_dR_board_prev(i+Ncontactpoints*(iNode-1),:) ;

        df5_global_dp_board(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(1,1) * df5_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,2) * df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,3) * df6_surf_dp_board(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dp_board(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(2,1) * df5_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,2) * df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,3) * df6_surf_dp_board(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dp_board(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(3,1) * df5_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,2) * df4_surf_dp_board(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,3) * df6_surf_dp_board(i+Ncontactpoints*(iNode-1),:) ;

        df5_global_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(1,1) * df5_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,2) * df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(1,3) * df6_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(2,1) * df5_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,2) * df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(2,3) * df6_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dp_board_prev(i+Ncontactpoints*(iNode-1),:) = 0 + R_board_3x3(3,1) * df5_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,2) * df4_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) + 0 + R_board_3x3(3,3) * df6_surf_dp_board_prev(i+Ncontactpoints*(iNode-1),:) ;


        df5_global_dp_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(1,1) * df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,2) * df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(1,3) * df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) ;
        df4_global_dp_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(2,1) * df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,2) * df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(2,3) * df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) ;
        df6_global_dp_dboard(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(3,1) * df5_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,2) * df4_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) + R_board_3x3(3,3) * df6_surf_dp_dboard(i+Ncontactpoints*(iNode-1),:) ;

      
        df5_fGlobal(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(1,1) * df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(1,2) * df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(1,3) * df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), :);
        df4_fGlobal(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(2,1) * df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(2,2) * df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(2,3) * df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), :);
        df6_fGlobal(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(3,1) * df5_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(3,2) * df4_fGlobal_surf(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(3,3) * df6_fGlobal_surf(i+Ncontactpoints*(iNode-1), :);


        df5_fGlobal_prev(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(1,1) * df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(1,2) * df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(1,3) * df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :);
        df4_fGlobal_prev(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(2,1) * df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(2,2) * df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(2,3) * df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :);
        df6_fGlobal_prev(i+Ncontactpoints*(iNode-1),:) = R_board_3x3(3,1) * df5_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(3,2) * df4_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :) + R_board_3x3(3,3) * df6_fGlobal_surf_prev(i+Ncontactpoints*(iNode-1), :);

        % df5_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(1,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(1,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(1,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+4);
        % df4_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(2,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(2,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(2,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+4);
        % df6_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(3,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(3,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(3,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+4);
        % 
        % 
        % df5_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(1,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(1,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(1,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+5);
        % df4_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(2,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(2,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(2,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+5);
        % df6_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(3,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(3,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(3,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+5);
        % 
        % 
        % df5_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(1,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(1,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(1,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+6);
        % df4_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(2,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(2,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(2,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+6);
        % df6_fGlobal(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(3,1) * fGlobal_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(3,2) * fGlobal_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(3,3) * fGlobal_surf(6*(i-1)+3, 6*(i-1)+6);
        % 
        % df5_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(1,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(1,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(1,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+4);
        % df4_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(2,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(2,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(2,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+4);
        % df6_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+4) = 0 + R_board_3x3(3,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+4) + 0 + R_board_3x3(3,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+4) + 0 + R_board_3x3(3,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+4);
        % 
        % df5_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(1,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(1,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(1,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+5);
        % df4_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(2,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(2,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(2,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+5);
        % df6_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+5) = 0 + R_board_3x3(3,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+5) + 0 + R_board_3x3(3,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+5) + 0 + R_board_3x3(3,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+5);
        % 
        % df5_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(1,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(1,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(1,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+6);
        % df4_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(2,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(2,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(2,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+6);
        % df6_fGlobal_prev(i+Ncontactpoints*(iNode-1),6*(i-1)+6) = 0 + R_board_3x3(3,1) * fGlobalprev_surf(6*(i-1)+2, 6*(i-1)+6) + 0 + R_board_3x3(3,2) * fGlobalprev_surf(6*(i-1)+1, 6*(i-1)+6) + 0 + R_board_3x3(3,3) * fGlobalprev_surf(6*(i-1)+3, 6*(i-1)+6);

    end

    fx_surf(iNode) = sum(f5_surf(:,iNode),1);
    fy_surf(iNode) = sum(f4_surf(:,iNode),1);
    fz_surf(iNode) = sum(f6_surf(:,iNode),1);

    FxCP_all(iNode) = sum(FxCP(:,iNode),1);
    FyCP_all(iNode) = sum(FyCP(:,iNode),1);
    FzCP_all(iNode) = sum(FzCP(:,iNode),1);

end


%% Constraints 
NcontactConstraints = 3*Ncontactpoints;%+6; % +6 3+3+3;

% Constraint value branch: equilibrium residual between the contact-point
% forces (FxCP/FyCP/FzCP, from the model states) and the global-frame contact
% forces derived from the surfboard buoyancy/contact model (f5/f4/f6_global),
% stacked per contact point and per node.
if strcmp(option,'confun') % objective value
    output = zeros(NcontactConstraints*(numNodes), 1);
    f = zeros(NcontactConstraints, 1);%numNodes);

    for iNode = 1:numNodes
        for i=1:Ncontactpoints
            f(3*(i-1)+1,:) = f5_global(i,iNode) - FxCP(i,iNode);%f4_surf(i,iNode) - FxCP(i,iNode);%f5_global(i,iNode)
            f(3*(i-1)+2,:) = f4_global(i,iNode) - FyCP(i,iNode);%f5_surf(i,iNode) - FyCP(i,iNode);%f4_global(i,iNode)
            f(3*(i-1)+3,:) = f6_global(i,iNode) - FzCP(i,iNode);%f6_surf(i,iNode) - FzCP(i,iNode);%f6_global(i,iNode)

        %    f(6*(i-1)+4,:) = fy_global_pos_prev(i,iNode) - yc_CP(i,iNode);
        %    f(6*(i-1)+5,:) = fx_global_pos_prev(i,iNode) - xc_CP(i,iNode);
        %    f(6*(i-1)+6,:) = fz_global_pos_prev(i,iNode) - zc_CP(i,iNode);
        end

        if noForce == 0
            f(6*Ncontactpoints+1,:) = fx_surf(iNode) - FxCP_all(iNode);
            f(6*Ncontactpoints+2,:) = fy_surf(iNode) - FyCP_all(iNode);
            f(6*Ncontactpoints+3,:) = fz_surf(iNode) - FzCP_all(iNode);
        end

        ic = (1:NcontactConstraints) + (iNode-1)*NcontactConstraints;
        output(ic,1) = f;
    end


% Jacobian branch: analytic derivatives of the same residual with respect
% to joint coordinates (q), surfboard orientation (R_board) and position
% (p_board), each also evaluated at the previous node ("prev") since the
% contact model depends on consecutive states.
elseif strcmp(option,'jacobian') % gradient_all
    output = zeros(NcontactConstraints*numNodes, size(X,1));
    f = zeros(NcontactConstraints, obj.model.nDofs);
    fprev = zeros(NcontactConstraints, obj.model.nDofs);
    fGlobal = zeros(NcontactConstraints, 6*Ncontactpoints);
    fGlobalprev = zeros(NcontactConstraints, 6*Ncontactpoints);

    fRboard = zeros(NcontactConstraints, nStates_R_board);
    fpboard = zeros(NcontactConstraints, 3);
    dfpboard = zeros(NcontactConstraints, 3);
    dfRboard = zeros(NcontactConstraints, 3);
    fRboardprev = zeros(NcontactConstraints, nStates_R_board);

    fpboardprev = zeros(NcontactConstraints, 3);
    fRboardprev = zeros(NcontactConstraints, 3);
    dfpboardprev = zeros(NcontactConstraints, 3);
    dfRboardprev = zeros(NcontactConstraints, 3);

    for iNode = 1:numNodes
        for i = 1:Ncontactpoints
            % CPs constraints
             f(3*(i-1)+1,:) = df5_global_dq(i+Ncontactpoints*(iNode-1),:);%df5_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            f(3*(i-1)+2,:) = df4_global_dq(i+Ncontactpoints*(iNode-1),:);%df4_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            f(3*(i-1)+3,:) = df6_global_dq(i+Ncontactpoints*(iNode-1),:);%df6_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            %
             fprev(3*(i-1)+1,:) = df5_global_dq_prev(i+Ncontactpoints*(iNode-1), :);
            fprev(3*(i-1)+2,:) = df4_global_dq_prev(i+Ncontactpoints*(iNode-1), :);
            fprev(3*(i-1)+3,:) = df6_global_dq_prev(i+Ncontactpoints*(iNode-1), :);
            % %
             fRboard(3*(i-1)+1,:) = df5_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            fRboard(3*(i-1)+2,:) = df4_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            fRboard(3*(i-1)+3,:) = df6_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            % %
             fRboardprev(3*(i-1)+1,:) = df5_global_dR_board_prev(i+Ncontactpoints*(iNode-1), :);
            fRboardprev(3*(i-1)+2,:) = df4_global_dR_board_prev(i+Ncontactpoints*(iNode-1), :);
            fRboardprev(3*(i-1)+3,:) = df6_global_dR_board_prev(i+Ncontactpoints*(iNode-1), :);
            %
             fpboard(3*(i-1)+1,:) = df5_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            fpboard(3*(i-1)+2,:) = df4_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            fpboard(3*(i-1)+3,:) = df6_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            % %
             fpboardprev(3*(i-1)+1,:) = df5_global_dp_board_prev(i+Ncontactpoints*(iNode-1), :);
            fpboardprev(3*(i-1)+2,:) = df4_global_dp_board_prev(i+Ncontactpoints*(iNode-1), :);
            fpboardprev(3*(i-1)+3,:) = df6_global_dp_board_prev(i+Ncontactpoints*(iNode-1), :);


             dfpboard(3*(i-1)+1,:) = df5_global_dp_dboard(i+Ncontactpoints*(iNode-1), :);
            dfpboard(3*(i-1)+2,:) = df4_global_dp_dboard(i+Ncontactpoints*(iNode-1), :);
            dfpboard(3*(i-1)+3,:) = df6_global_dp_dboard(i+Ncontactpoints*(iNode-1), :);

             dfRboard(3*(i-1)+1,:) = df5_global_dR_dboard(i+Ncontactpoints*(iNode-1), :);
            dfRboard(3*(i-1)+2,:) = df4_global_dR_dboard(i+Ncontactpoints*(iNode-1), :);
            dfRboard(3*(i-1)+3,:) = df6_global_dR_dboard(i+Ncontactpoints*(iNode-1), :);


             fGlobal(3*(i-1)+1,6*(i-1)+4:6*(i-1)+6) =  df5_fGlobal(i+Ncontactpoints*(iNode-1), :); %6*(i-1)+4:6*(i-1)+6
            fGlobal(3*(i-1)+2,6*(i-1)+4:6*(i-1)+6) =  df4_fGlobal(i+Ncontactpoints*(iNode-1), :);
            fGlobal(3*(i-1)+3,6*(i-1)+4:6*(i-1)+6) =  df6_fGlobal(i+Ncontactpoints*(iNode-1), :);

             fGlobalprev(3*(i-1)+1,6*(i-1)+4:6*(i-1)+6) =  df5_fGlobal_prev(i+Ncontactpoints*(iNode-1), :);
            fGlobalprev(3*(i-1)+2,6*(i-1)+4:6*(i-1)+6) =  df4_fGlobal_prev(i+Ncontactpoints*(iNode-1), :);
            fGlobalprev(3*(i-1)+3,6*(i-1)+4:6*(i-1)+6) =  df6_fGlobal_prev(i+Ncontactpoints*(iNode-1), :);


         %   fprev(6*(i-1)+4,:) = dfy_global_pos_dq_prev(i+(iNode-1)*Ncontactpoints,:);
         %   fprev(6*(i-1)+5,:) = dfx_global_pos_dq_prev(i+(iNode-1)*Ncontactpoints,:);
         %   fprev(6*(i-1)+6,:) = dfz_global_pos_dq_prev(i+(iNode-1)*Ncontactpoints,:);

            %
            fGlobal(3*(i-1)+1, 6*(i-1)+1) = -1;
            fGlobal(3*(i-1)+2, 6*(i-1)+2) = -1;
            fGlobal(3*(i-1)+3, 6*(i-1)+3) = -1;

         %   fGlobalprev(6*(i-1)+4, 6*(i-1)+5) = -1;
         %   fGlobalprev(6*(i-1)+5, 6*(i-1)+4) = -1;
         %   fGlobalprev(6*(i-1)+6, 6*(i-1)+6) = -1;


            if noForce == 0
                fGlobal(6*Ncontactpoints+1,6*(i-1)+4:6*(i-1)+6) = sum(df5_fGlobal(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), 6*(i-1)+4:6*(i-1)+6),1);
                fGlobal(6*Ncontactpoints+2,6*(i-1)+4:6*(i-1)+6) = sum(df4_fGlobal(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), 6*(i-1)+4:6*(i-1)+6),1);
                fGlobal(6*Ncontactpoints+3,6*(i-1)+4:6*(i-1)+6) = sum(df6_fGlobal(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), 6*(i-1)+4:6*(i-1)+6),1);

                fGlobal(6*Ncontactpoints+1, 6*(i-1)+1) = -1;%
                fGlobal(6*Ncontactpoints+2, 6*(i-1)+2) = -1;%- 1/(numNodes-1);%/numNodes*2;
                fGlobal(6*Ncontactpoints+3, 6*(i-1)+3) = -1;%
            end
        end
        %
        if noForce == 0
            f(6*Ncontactpoints+1,:) = sum(df5_global_dq(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df5_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            f(6*Ncontactpoints+2,:) = sum(df4_global_dq(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df4_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            f(6*Ncontactpoints+3,:) = sum(df6_global_dq(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df6_surf_dq(i+(iNode-1)*Ncontactpoints, :);
            %
            fprev(6*Ncontactpoints+1,:) = sum(df5_global_dq_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fprev(6*Ncontactpoints+2,:) = sum(df4_global_dq_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fprev(6*Ncontactpoints+3,:) = sum(df6_global_dq_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            % %
            fRboard(6*Ncontactpoints+1,:) = sum(df5_global_dR_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df5_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            fRboard(6*Ncontactpoints+2,:) = sum(df4_global_dR_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df4_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            fRboard(6*Ncontactpoints+3,:) = sum(df6_global_dR_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df6_global_dR_board(i+(iNode-1)*Ncontactpoints, :);
            % %
            fRboardprev(6*Ncontactpoints+1,:) = sum(df5_global_dR_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fRboardprev(6*Ncontactpoints+2,:) = sum(df4_global_dR_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fRboardprev(6*Ncontactpoints+3,:) = sum(df6_global_dR_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            %
            fpboard(6*Ncontactpoints+1,:) = sum(df5_global_dp_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df5_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            fpboard(6*Ncontactpoints+2,:) = sum(df4_global_dp_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df4_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            fpboard(6*Ncontactpoints+3,:) = sum(df6_global_dp_board(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1),:),1);%df6_global_dp_board(i+(iNode-1)*Ncontactpoints, :);
            % %
            fpboardprev(6*Ncontactpoints+1,:) = sum(df5_global_dp_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fpboardprev(6*Ncontactpoints+2,:) = sum(df4_global_dp_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fpboardprev(6*Ncontactpoints+3,:) = sum(df6_global_dp_board_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);


            dfpboard(6*Ncontactpoints+1,:) = sum(df5_global_dp_dboard(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            dfpboard(6*Ncontactpoints+2,:) = sum(df4_global_dp_dboard(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            dfpboard(6*Ncontactpoints+3,:) = sum(df6_global_dp_dboard(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);


            fGlobalprev(6*Ncontactpoints+1,:) = sum(df5_fGlobal_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fGlobalprev(6*Ncontactpoints+2,:) = sum(df4_fGlobal_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);
            fGlobalprev(6*Ncontactpoints+3,:) = sum(df6_fGlobal_prev(Ncontactpoints*(iNode-1)+1:Ncontactpoints+Ncontactpoints*(iNode-1), :),1);


        end


        % write derivatives in jacobian matrix (output)
        ic = (1:NcontactConstraints) + (iNode-1)*NcontactConstraints;
        icGlobal = (1:NcontactConstraints) + (iNode-1)*NcontactConstraints;
        icBoard = (1:NcontactConstraints) + (iNode-1)*NcontactConstraints;

        if numNodes > 1% && iNode < numNodes
            output(ic, idx_q(:,iNode)) = f;
            output(icGlobal, idxCP_global(:,iNode)) = fGlobal;

            output(icBoard, idx_R_board(:,iNode)) = fRboard;
            output(icBoard, idx_p_board(:,iNode)) = fpboard;
            output(icBoard, idx_dR_board(:,iNode)) = dfRboard;%prev;
            output(icBoard, idx_dp_board(:,iNode)) = dfpboard;%prev;

            output(ic, idx_q(:,iNode+1)) = fprev;
            output(icGlobal, idxCP_global(:,iNode+1)) = fGlobalprev;
            % 
            output(icBoard, idx_R_board(:,iNode+1)) = fRboardprev;
            output(icBoard, idx_p_board(:,iNode+1)) = fpboardprev;
            output(icBoard, idx_dR_board(:,iNode+1)) = dfRboardprev;
            output(icBoard, idx_dp_board(:,iNode+1)) = dfpboardprev;
        else
            output(ic, idx_q(:,iNode)) = f;
            output(icGlobal, idxCP_global(:,iNode)) = fGlobal;

            output(icBoard, idx_R_board(:,iNode)) = fRboard;
            output(icBoard, idx_p_board(:,iNode)) = fpboard;
            output(icBoard, idx_dR_board(:,iNode)) = dfRboard;
            output(icBoard, idx_dp_board(:,iNode)) = dfpboard;
        end
        % else
        %     if numNodes > 1
        %         output(ic, idx_q(:,numNodes)) = fprev;
        %         output(icGlobal, idxCP_global(:,numNodes)) = fGlobalprev;
        %         output(icBoard, idx_R_board(:,numNodes)) = fRboardprev;
        %         output(icBoard, idx_p_board(:,numNodes)) = fpboardprev;
        %     end
        % end


        if isfield(obj.idx, 'dur')
            fdur = zeros(NcontactConstraints, 1);
            idx_dur = obj.idx.dur;

            for i=1:Ncontactpoints
                fdur(3*(i-1)+1,:) = df5_global_ddur(i, iNode);
                fdur(3*(i-1)+2,:) = df4_global_ddur(i, iNode);
                fdur(3*(i-1)+3,:) = df6_global_ddur(i, iNode);
            end

            %
            if noForce == 0
                fdur(6*Ncontactpoints+1,:) = sum(df5_global_ddur(:, iNode),1);% - dFx_water_ddur(iNode,:);
                fdur(6*Ncontactpoints+2,:) = sum(df4_global_ddur(:, iNode),1);% - dFy_water_ddur(iNode,:);
                fdur(6*Ncontactpoints+3,:) = sum(df6_global_ddur(:, iNode),1);% - dFz_water_ddur(iNode,:);
            end
            output(ic, idx_dur) = fdur;
        else
            % ?
        end

    end

    if ~isempty(find(~isfinite(output(:)), 1))
        warning('Non-finite values found in jacobian');
        keyboard
    end

    informoutput = sparse(output);

else
    error('Unknown option.');
end


end