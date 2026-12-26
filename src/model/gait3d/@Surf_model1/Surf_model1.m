%======================================================================
%> @file @Surf_model1.m
%> @brief Matlab class describing the 1st surfer-surfboard model
%>
%> @details This class tilts the ground by a defined degree. Ground contact
%> is modelled through penetrated volume from the board and according
%> material parameters of the ground.
%> A surfboard was developed as separate rigid body using separate surf
%> states which includes Euler angles for orientation fo the surfboard,
%> and the position of the surfboard.
%>
%> @author Ronja Moeser
%> @date Dezember, 2024
%>
%>---------------------------------------------------------------------
%> adapted from:
%>
%> @file @Gait3d_slope.m
%> @brief Matlab class describing the Gait3d model
%>
%> @author Alexander, Ton, Eva, Anne, Marlies
%> @date October 2023
%======================================================================


classdef Surf_model1 < Gait3d % the class is a subclass of Gait3d

    properties(SetAccess = protected)
        scalebodyheight
        scalebodymass
        surfboard
        states_all
        constraints_all
        nStates_all
        nConstraints_all
    end


    methods
        %======================================================================
        %> @brief Constructor setting default Gait3d_sloep object
        %>
        %> @details
        %> Initializes the model and builds and initializes the mex function
        %> by calling the constructor Gait3d.Gait3d().
        %>
        %> @param   opensimfile     String: Opensim file with path, name and extension
        %> @param   parameterfile   String: Path of Excel file with parameter information
        %> @param   curRearFoot     String: Current rear foot on surfboard
        %> @param   scalebodyheight String: Height of participants
        %> @param   scalebodymass   String: Mass of participants

        %> @retval  obj             Surf_model1 class object
        %======================================================================
        function [obj] = Surf_model1(opensimfile, parameterfile, curRearFoot, scalebodyheight, scalebodymass)
            % call Gait3d constructor opensimfile,
            obj = obj@Gait3d(opensimfile);

            obj.surfboard.parameterfile = parameterfile;
            obj.surfboard.curRearFoot = curRearFoot;      % current rear foot

            if nargin > 3
                obj.bodyheight = scalebodyheight;
                if nargin > 4
                    obj.bodymass = scalebodymass;

                end
            end

            obj.initSurfboard
            obj.update_statesSurfboard
            obj.update_constraintsSurfboard


        end


    end

    methods(Access = public)

        %======================================================================
        %> @brief Function to compute implicit differential equation for 3D musculoskeletal model
        %>
        %> @details
        %> This function calls the mex file of Gait3d.c:
        %> [f, dfdx, dfdxdot, dfdumus, dfdMextra]  = Gait3d('Dynamics',x,xdot,umus,Mextra);
        %>
        %> with the neural excitation umus and the extra torques Mextra.
        %>
        %> The dynamic residuals will be between fmin and fmax when inputs
        %> satisfy system dynamics: fmin <= f(x,dx/dt,umus,Mextra) <= fmax
        %>
        %> The last four outputs are optional and some computation time is saved if you do
        %> not request all of them.
        %>
        %> Compared to Gait3d.getDynamics we overwrite the dynamics of the
        %> ground contact using the equations of Dieter Heinrich.
        %> Ground reaction forces are removed and later added again through
        %> forceFootBoardEquilibrium constraint.
        %>
        %>
        %> @param   obj     Gait3d class object
        %> @param   x       Double array: State of the model (Gait3d.nStates x 1)
        %> @param   xdot    Double array: State derivatives (Gait3d.nStates x 1)
        %> @param   u       Double array: Controls of the model (Gait3d.nControls x 1)
        %>
        %> @retval  f       Double array: Dynamic residuals (Gait3d.nConstraints x 1)
        %> @retval	dfdx	(optional) Double matrix: Transpose of Jacobian matrix df/dx 		(Gait3d.nStates x Gait3d.nConstraints)
        %> @retval	dfdxdot	(optional) Double matrix: Transpose of Jacobian matrix df/dxdot 	(Gait3d.nStates x Gait3d.nConstraints)
        %> @retval	dfdu	(optional) Double matrix: Transpose of Jacobian matrix df/du        (Gait3d.nControls x Gait3d.nConstraints)

        %======================================================================
        function [f, dfdx, dfdxdot, dfdu] = getDynamics(obj,x,xdot,u)

            %Get Dynamics to overwrite
            [f, dfdx, dfdxdot, dfdu] = getDynamics@Gait3d(obj,x,xdot,u);

            isCP = strcmp(obj.constraints.type, 'CP');
            idxEqu1 = find(isCP & strcmp(obj.constraints.equation, 'equality 1'));   % xc -> f1 = xcloc - contact__xp
            idxEqu2 = find(isCP & strcmp(obj.constraints.equation, 'equality 2'));   % yc -> f2 = ycloc - contact__yp
            idxEqu3 = find(isCP & strcmp(obj.constraints.equation, 'equality 3'));   % zc -> f3 = zcloc - contact__zp
            idxEqu4 = find(isCP & strcmp(obj.constraints.equation, 'equality 4'));   % Fy -> f4 = (Fy + 100 * 0.5 * (yc - sqrt(yc^2 + 0.001^2)) * (1 - 0.75*ycdot))
            idxEqu5 = find(isCP & strcmp(obj.constraints.equation, 'equality 5'));   % Fx -> f5 = (Fx + Fy * xcdot / sqrt(xcdot^2 + 1e-4))
            idxEqu6 = find(isCP & strcmp(obj.constraints.equation, 'equality 6'));   % Fz -> f6 = (Fz + Fy * zcdot / sqrt(zcdot^2 + 1e-4))

            % Initialize a logical mask with zeros values for all indices.
            filtered_f = f;
            filtered_dfdx = dfdx;
            filtered_dfdxdot = dfdxdot;
            filtered_dfdu = dfdu;

            % Update the mask for each set of indices to remove.
            % Remove (set zero) equality 4-6
            filtered_f(idxEqu4) = 0;
            filtered_f(idxEqu5) = 0;
            filtered_f(idxEqu6) = 0;

            % filtered_f(idxEqu1) = 0;
            % filtered_f(idxEqu2) = 0;
            % filtered_f(idxEqu3) = 0;

            filtered_dfdx(:,idxEqu4) = 0;
            filtered_dfdx(:,idxEqu5) = 0;
            filtered_dfdx(:,idxEqu6) = 0;

            % filtered_dfdx(:,idxEqu1) = 0;
            % filtered_dfdx(:,idxEqu2) = 0;
            % filtered_dfdx(:,idxEqu3) = 0;

            filtered_dfdu(:,idxEqu4) = 0;
            filtered_dfdu(:,idxEqu5) = 0;
            filtered_dfdu(:,idxEqu6) = 0;

            % filtered_dfdu(:,idxEqu1) = 0;
            % filtered_dfdu(:,idxEqu2) = 0;
            % filtered_dfdu(:,idxEqu3) = 0;

            filtered_dfdxdot(:,idxEqu4) = 0;
            filtered_dfdxdot(:,idxEqu5) = 0;
            filtered_dfdxdot(:,idxEqu6) = 0;

            % filtered_dfdxdot(:,idxEqu1) = 0;
            % filtered_dfdxdot(:,idxEqu2) = 0;
            % filtered_dfdxdot(:,idxEqu3) = 0;

            f = filtered_f;
            dfdx = filtered_dfdx;
            dfdu = filtered_dfdu;
            dfdxdot = filtered_dfdxdot;

        end


        %======================================================================
        %> @brief Function to compute deepest point on surf board and
        %> center of board depending on the horizontal and vertical axis
        %> an derivative by q from both
        %>
        %> @details
        %> Contact dynamics of surfing model depends on penetration depth
        %> of surf board with ground
        %>
        %>
        %>
        %> @param   obj                 Gait3d class object
        %> @param   x                   Double array: State of the model (Gait3d.nStates x 1)
        %> @param   x_surf              Double array: surf states (6 x 1)
        %> @param   rearFoot            String: current rear foot on surfboard
        %> @param   center_board_foot   String: Current rear foot on surfboard
        %> @param   b                   Double: long semi axiss of surfboard
        %> @param   a                   String: short semi axiss of surfboard
        %>
        %>
        %> @retval  p_deep              Double array: Global location of deepest point on board           (3 x Gait3d.nNodes)
        %> @retval	dp_deep_dq	        Double matrix: Derivative for Jacobian matrix dpoint_deep/dq      (3 x Gait3d.nDoFs)
        %> @retval	dp_deep_dR_board    Double matrix: Derivative for Jacobian matrix dpoint_deep/dR_board  (3 x 3)
        %> @retval	dp_deep_dp_board    Double matrix: Derivative for Jacobian matrix dpoint_deep/dp_board  (3 x 3)
        %> @retval	center_s	        Double array: Global location of center of elliptical surf board  (3 x Gait3d.nNodes)
        %> @retval	dcenter_dq	        Double matrix: Derivative for Jacobian matrix dcenter_s/dq        (3 x Gait3d.nDoFs)
        %> @retval	dcenter_dR_board    Double matrix: Derivative for Jacobian matrix dcenter_s/ddR_board (3 x 3)
        %> @retval	dcenter_dp_board	Double matrix: Derivative for Jacobian matrix dcenter_s/ddp_board (3 x 3)

        %======================================================================
        function [p_deep, dp_deep_dq, dp_deep_dR_board, dp_deep_dp_board, center_s, dcenter_dq, dcenter_dR_board, dcenter_dp_board] = getPointOnBoard(obj, x, x_surf, rearFoot, center_board_foot, b, a)

            nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
            nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

            % calculate position and orientation of calcneus at rear foot
            [p_calc, R_calc, dp_calc_dq, dR_calc_dq] = obj.getCalcnRear(x);

            % orientation of surfboard
            [R_board, dR_board_dq, dR_board_dR_board, R_boardT, dR_boardT_dq, dR_boardT_dR_board] = obj.getBoardOrientation(x_surf);

            % position of rear calcn on surfboard
            p_board_calc = x_surf(strcmp('p_board', obj.surfboard.states.type));
            dp_board_dq = zeros(3, obj.nDofs);
            dp_board_dp_board = eye(3);

            % center of surfboard in global coordinates
            if strcmp(rearFoot, 'left')
                center_board_foot = [1, 1, 1] .* center_board_foot;  % [-1, 1, -1] or [1, 1, 1]
                center_board_foot(2) = 0; % board is assumed to be 2D
                center_s = p_board_calc + R_board * center_board_foot';
            elseif strcmp(rearFoot, 'right')
                center_board_foot = [1, 1, -1] .* center_board_foot;  % [1, 1, -1]
                center_board_foot(2) = 0; % board is assumed to be 2D
                center_s = p_board_calc + R_board * center_board_foot';
            else
                Error('Choose either right or left foot');
            end
            % similar to getCenterSurfboard
            % center_s = obj.getCenterSurfboard(x,x_surf);

            % Rotation matrix entries
            R_calcT = R_calc';
            dR_calcT_dq = [dR_calc_dq(1,:); dR_calc_dq(4,:); dR_calc_dq(7,:); ...
                dR_calc_dq(2,:); dR_calc_dq(5,:); dR_calc_dq(8,:); ...
                dR_calc_dq(3,:); dR_calc_dq(6,:); dR_calc_dq(9,:)];
            R23 = R_board(2,3);
            R21 = R_board(2,1);
            dR23_dq = dR_board_dq(6,:);
            dR21_dq = dR_board_dq(4,:);
            dR23_dR_board = dR_board_dR_board(8,:);
            dR21_dR_board = dR_board_dR_board(2,:);

            % Euler angles (1st rotation around z, 2nd around y and 3rd around x)
            theta_x = atan2(R_board(3,2), R_board(3,3));                          % angle for rotation around x-axis
            theta_y = atan2(-R_board(3,1), sqrt(R_board(3,2)^2+R_board(3,3)^2));  % angle for rotation around y-axis  -> or: asin(-R_calc(3,1)) ?
            theta_z = atan2(R_board(2,1),R_board(1,1));                           % angle for rotation around z-axis

            % Angle of deepest point around ellipse (= surf board)
            % = angle between z_surf-axis and line between center and deepest point
            phi_deep = atan((b/a) * (R23 / R21)) + pi * ((theta_z + abs(theta_z)) / (2*theta_z));

            % Ellipse cooridnates (in surf coordinates)
            base_ell = [a*cos(phi_deep); 0; b*sin(phi_deep)];

            % Deepest penetration point (in global coordinates)
            if R21 ~= 0 && R23 ~= 0 % board lies on water
                p_deep = R_board * base_ell + center_s;
            else
                p_deep = [0;0;0];
            end

            % Derivatives
            if R21 ~= 0 && R23 ~= 0 % board lies on water
                drcp_dq_x(:) = (b^2 * R23 * (R21 * dR23_dq - R23*dR21_dq)) / (a*R21^3 * (((b^2*R23^2)/(a^2*R21^2)) + 1)^(3/2));
                drcp_dq_z(:) = -(a*b^2*(R21*dR23_dq - R23*dR21_dq))/(sqrt(((b^2*R23^2)/(a^2*R21^2))+1)*(a^2*R21^2+b^2*R23^2));
                drcp_dR_board_x(:) = (b^2 * R23 * (R21 * dR23_dR_board - R23*dR21_dR_board)) / (a*R21^3 * (((b^2*R23^2)/(a^2*R21^2)) + 1)^(3/2));
                drcp_dR_board_z(:) = -(a*b^2*(R21*dR23_dR_board - R23*dR21_dR_board))/(sqrt(((b^2*R23^2)/(a^2*R21^2))+1)*(a^2*R21^2+b^2*R23^2));
            else
                drcp_dq_x(:) = zeros(1, obj.nDofs);
                drcp_dq_z(:) = zeros(1, obj.nDofs);
                drcp_dR_board_x(:) = zeros(1, nStates_R_board);
                drcp_dR_board_z(:) = zeros(1,nStates_p_board);
            end

            d_center_x_dq = dp_board_dq(1,:) + dR_board_dq(1,:).* center_board_foot(1) +  dR_board_dq(2,:).* center_board_foot(2) +  dR_board_dq(3,:).* center_board_foot(3);
            d_center_y_dq = dp_board_dq(2,:) + dR_board_dq(4,:).* center_board_foot(1) +  dR_board_dq(5,:).* center_board_foot(2) +  dR_board_dq(6,:).* center_board_foot(3);
            d_center_z_dq = dp_board_dq(3,:) + dR_board_dq(7,:).* center_board_foot(1) +  dR_board_dq(8,:).* center_board_foot(2) +  dR_board_dq(9,:).* center_board_foot(3);

            d_center_x_dR_board = 0 + dR_board_dR_board(1,:).* center_board_foot(1) +  dR_board_dR_board(4,:).* center_board_foot(2) +  dR_board_dR_board(7,:).* center_board_foot(3);
            d_center_y_dR_board = 0 + dR_board_dR_board(2,:).* center_board_foot(1) +  dR_board_dR_board(5,:).* center_board_foot(2) +  dR_board_dR_board(8,:).* center_board_foot(3);
            d_center_z_dR_board = 0 + dR_board_dR_board(3,:).* center_board_foot(1) +  dR_board_dR_board(6,:).* center_board_foot(2) +  dR_board_dR_board(9,:).* center_board_foot(3);
            d_center_x_dp_board = dp_board_dp_board(1,:);
            d_center_y_dp_board = dp_board_dp_board(2,:);
            d_center_z_dp_board = dp_board_dp_board(3,:);

            dcenter_dq = [d_center_x_dq; d_center_y_dq; d_center_z_dq];
            dcenter_dR_board = [d_center_x_dR_board; d_center_y_dR_board; d_center_z_dR_board];
            dcenter_dp_board = [d_center_x_dp_board; d_center_y_dp_board; d_center_z_dp_board];

            if R21 ~= 0 && R23 ~= 0 % board lies on water
                dp_deep_x_dq = d_center_x_dq + dR_board_dq(1,:) * (a * cos(phi_deep)) + R_board(1,1) * drcp_dq_x + dR_board_dq(3,:) * (b * sin(phi_deep)) + R_board(1,3) * drcp_dq_z;
                dp_deep_y_dq = d_center_y_dq + dR_board_dq(4,:) * (a * cos(phi_deep)) + R_board(2,1) * drcp_dq_x + dR_board_dq(6,:) * (b * sin(phi_deep)) + R_board(2,3) * drcp_dq_z;
                dp_deep_z_dq = d_center_z_dq + dR_board_dq(7,:) * (a * cos(phi_deep)) + R_board(3,1) * drcp_dq_x + dR_board_dq(9,:) * (b * sin(phi_deep)) + R_board(3,3) * drcp_dq_z;
                dp_deep_x_dR_board = d_center_x_dR_board + dR_board_dR_board(1,:) * (a * cos(phi_deep)) + R_board(1,1) * drcp_dR_board_x + dR_board_dR_board(7,:) * (b * sin(phi_deep)) + R_board(1,3) * drcp_dR_board_z;
                dp_deep_y_dR_board = d_center_y_dR_board + dR_board_dR_board(2,:) * (a * cos(phi_deep)) + R_board(2,1) * drcp_dR_board_x + dR_board_dR_board(8,:) * (b * sin(phi_deep)) + R_board(2,3) * drcp_dR_board_z;
                dp_deep_z_dR_board = d_center_z_dR_board + dR_board_dR_board(3,:) * (a * cos(phi_deep)) + R_board(3,1) * drcp_dR_board_x + dR_board_dR_board(9,:) * (b * sin(phi_deep)) + R_board(3,3) * drcp_dR_board_z;
                dp_deep_x_dp_board = d_center_x_dp_board;
                dp_deep_y_dp_board = d_center_y_dp_board;
                dp_deep_z_dp_board = d_center_z_dp_board;

                p_deep = [p_deep(1), p_deep(2), p_deep(3)]';
                dp_deep_dq = [dp_deep_x_dq; dp_deep_y_dq; dp_deep_z_dq];
                dp_deep_dR_board = [dp_deep_x_dR_board; dp_deep_y_dR_board; dp_deep_z_dR_board];
                dp_deep_dp_board = [dp_deep_x_dp_board; dp_deep_y_dp_board; dp_deep_z_dp_board];
            else
                dp_deep_dq = zeros(3, obj.nDofs);
                dp_deep_dR_board = zeros(3, nStates_R_board);
                dp_deep_dp_board = zeros(3, nStates_p_board);
            end
        end

        %======================================================================
        %> @brief Function to compute deepest point on surf board and
        %> center of board depending on the horizontal and vertical axis
        %> an derivative by q from both
        %>
        %> @details
        %>
        %> Contact dynamics of surfing model depends on penetration depth
        %> of surf board with ground
        %>
        %>
        %>
        %> @param   obj                 Gait3d class object
        %> @param   x                   Double array: State of the model (Gait3d.nStates x 1)
        %> @param   x_prev              Double array: previous State of the model (Gait3d.nStates x 1)
        %> @param   x_surf              Double array: surf states  (6 x 1)
        %> @param   x_surf_prev         Double array: previous surf states (6 x 1)
        %> @param   numNodes            Double: number of notes
        %> @param   dur                 Double: duration
        %>
        %>
        %>
        %> @retval  Fpp_x, Fpp_y, Fpp_z                     Double array: water force in x,y,z direction on surfboard at surface
        %> @retval  dFpp_x_dq, dFpp_y_dq, dFpp_z_dq         Double matrix: Derivative for Jacobian matrix dF_pp/dq   (3 x Gait3d.nDoFs)
        %> @retval	dFpp_x_ddur, dFpp_y_ddur, dFpp_z_ddur   Double matrix: Derivative for Jacobian matrix dF_pp/ddur (3 x 1)
        %> @retval  dFpp_x_prev_dq, dFpp_y_prev_dq, dFpp_z_prev_dq         Double matrix: Derivative for Jacobian matrix dF_pp_prev/dq   (3 x Gait3d.nDoFs)
        %> @retval	dFpp_x_dR_board, dFpp_y_dR_board, dFpp_z_dR_board      Double matrix: Derivative for Jacobian matrix dF_pp/dR_board (3 x 3)
        %> @retval	dFpp_x_dp_board, dFpp_y_dp_board, dFpp_z_dp_board      Double matrix: Derivative for Jacobian matrix dF_pp/dp_board (3 x 3)
        %> @retval  p_focus                                 Double array: focus point using for moment of water on surfboard  (3x1)
        %> @retval  p_rot                                   Double array: rotation point using for moment of water on surfboard (3x1)
        %> @retval  dp_focus_dq                             Double matrix: Derivative for Jacobian matrix dp_focus/dq   (3 x Gait3d.nDoFs)
        %> @retval  dp_focus_dR_board                       Double matrix: Derivative for Jacobian matrix dp_focus/dR_board   (3 x 3)
        %> @retval  dp_focus_dp_board                       Double matrix: Derivative for Jacobian matrix dp_focus/dp_board   (3 x 3)
        %> @retval  dp_rot_dq                               Double matrix: Derivative for Jacobian matrix dp_rot/dq   (3 x Gait3d.nDoFs)
        %> @retval  dp_rot_dR_board                         Double matrix: Derivative for Jacobian matrix dp_rot/dR_board   (3 x 3)
        %> @retval  dp_rot_dp_board                         Double matrix: Derivative for Jacobian matrix dp_rot/dp_board   (3 x 3)
        %======================================================================
        function [Fpp_x, Fpp_y, Fpp_z, dFpp_x_dq, dFpp_y_dq, dFpp_z_dq, dFpp_x_ddur, dFpp_y_ddur, dFpp_z_ddur, dFpp_x_prev_dq, dFpp_y_prev_dq, dFpp_z_prev_dq, dFpp_x_dR_board,dFpp_y_dR_board,dFpp_z_dR_board, dFpp_x_dp_board,dFpp_y_dp_board,dFpp_z_dp_board, p_focus, p_rot, dp_focus_dq,dp_focus_dR_board,dp_focus_dp_board,dp_rot_dq,dp_rot_dR_board,dp_rot_dp_board] = getBoardForce(obj, x, x_prev, x_surf, x_surf_prev, numNodes, dur)


            %% Drag Parameters
            % Flow rate of wave
            Q = obj.surfboard.waterContactParameters.Q;              % -8.2
            % Width of wave
            b_wave = obj.surfboard.waterContactParameters.bWave;     % 8
            % Depth of wave
            % d_wave = obj.surfboard.waterContactParameters.dWave;     % 0.48
            d_wave = 0.6;
            % Drag coefficients
            cdx_R = obj.surfboard.waterContactParameters.cDx;        % 0.04
            cdz_R = obj.surfboard.waterContactParameters.cDz;        % 0.04
            cdy_R = obj.surfboard.waterContactParameters.cLy;        % 0.8
            % Density of water
            rho = obj.surfboard.waterContactParameters.rho;          % 1 * 1e+3

            %% Surfboard Parameters
            rearFoot = obj.surfboard.curRearFoot;
            center_board_foot = obj.surfboard.center_board_foot;
            b = obj.surfboard.boardParameters.b;
            a = obj.surfboard.boardParameters.a;
            h = obj.surfboard.boardParameters.h;

            %% calculate deepest point on board

            % Bodyweight for normalizing forces
            bodyweight = obj.bodymass * -obj.gravity(2);
            board_weight = obj.surfboard.boardParameters.mass * -obj.gravity(2);

            % number of surf states
            nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
            nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

            % Deepest penetration point
            [p_deep(:), dp_deep_dq(:,:), dp_deep_dR_board, dp_deep_dp_board, center_s(:), dcenter_dq(:,:), dcenter_dR_board, dcenter_dp_board] = obj.getPointOnBoard(x, x_surf, rearFoot, center_board_foot, b, a);
            [~,~,~,~, center_s_prev(:), dcenter_dq_prev(:,:), dcenter_dR_board_prev, dcenter_dp_board_prev] = obj.getPointOnBoard(x_prev, x_surf_prev, rearFoot, center_board_foot, b, a);

            % Find point of deepest penetration for standing in global
            % coordinates
            if numNodes == 1
                center_s_prev(:) = zeros(size(center_s(:),1), size(center_s(:),2));
                dcenter_dq_prev(:,:) = zeros(size(dcenter_dq(:,:),1), size(dcenter_dq(:,:),2), size(dcenter_dq(:,:),3));
            end

            % calculate position and orientation of calcneus at rear foot
            [p_calc, R_calc, dp_calc_dq, dR_calc_dq] = obj.getCalcnRear(x);
            [~, R_calc_prev, ~, dR_calc_prev_dq] = obj.getCalcnRear(x_prev);

            R_calcT = R_calc';
            dR_calcT_dq = [dR_calc_dq(1,:); dR_calc_dq(4,:); dR_calc_dq(7,:); ...
                dR_calc_dq(2,:); dR_calc_dq(5,:); dR_calc_dq(8,:); ...
                dR_calc_dq(3,:); dR_calc_dq(6,:); dR_calc_dq(9,:)];

            % orientation of surfboard
            [R_board, dR_board_dq, dR_board_dR_board, R_boardT, dR_boardT_dq, dR_boardT_dR_board] = obj.getBoardOrientation(x_surf);


            % derivatives of cd_R =  [cdx_R; cdy_R; cdz_R];
            cdx_R_dq(:) = 0;
            cdy_R_dq(:) = 0;
            cdz_R_dq(:) = 0;

            %% Factors of forces
            % Get velocity of surfer
            if numNodes < 2
                v_surf = 0;
            else
                v_surf = (center_s(1, 3) - center_s_prev(1, 3)) / (dur / numNodes);
            end

            % Derivatives of veloctiy
            dv_surf_dq = dcenter_dq(3,:) / (dur / numNodes);
            % dv_surf_prev_dq = - dcenter_dq_prev(3,:) / (dur / numNodes);
            dv_surf_ddur = -(center_s(1,3) - center_s_prev(1,3)) * numNodes / (dur)^2;
            dv_surf_dR_board = dcenter_dR_board(3,:) / (dur / numNodes);
            dv_surf_dp_board = dcenter_dp_board(3,:) / (dur / numNodes);

            % velocity of the river wave
            v_wave = Q / (b_wave * d_wave);

            % Factor for Force in global x-direction
            Sw = 0.5 .* cdx_R  .* rho .* v_wave^2;
            dSw_dq = 0.5 .* cdx_R_dq(:) .* rho .* v_wave^2;  % = 0

            % Factor for Force in global z-direction (in movement direction of surfer)
            Sz = 0.5 * cdz_R  * rho * v_surf^2;
            dSz_dq = 0.5 * cdz_R_dq(:) * rho *  v_surf^2 + 0.5 * cdz_R  * rho * 2 * v_surf * dv_surf_dq(:);
            % dSz_prev_dq = 0.5 * cdz_R_dq(:) * rho *  v_surf^2 + 0.5 * cdz_R  * rho * 2 * v_surf * dv_surf_prev_dq(:);
            dSz_ddur = 0.5 * cdz_R  * rho *  2 * v_surf * dv_surf_ddur;
            dSz_dR_board = 0.5 * cdz_R  * rho * 2 * v_surf * dv_surf_dR_board(:);
            dSz_dp_board = 0.5 * cdz_R  * rho * 2 * v_surf * dv_surf_dp_board(:);

            %% Geometrical parameters A and L

            % Normal of the board
            normal = [0, 1, 0] * R_board;
            normNormal = norm(normal);
            normal = normal/normNormal;


            % Translation matrix rotation indices
            R21 = R_board(2,1);     % Ryx
            R23 = R_board(2,3);     % Ryz
            dR21_dq = dR_board_dq(4,:);
            dR23_dq = dR_board_dq(6,:);
            dR21_dR_board = dR_board_dR_board(2,:);  % dR_board_dR_board(4,:);
            dR23_dR_board = dR_board_dR_board(8,:);  % dR_board_dR_board(6,:);

            % Intersection between water level and surfboard; intersection points are at the edge of the ellipse
            % Angle of intersection points on elliptical board
            % (approximation that y=0)  -> see Ali's work
            % alpha1 = -atan((R21 * a) / (R23 * b));
            % alpha2 = -atan((R21 * a) / (R23 * b)) + pi;

            % with translation: y~=0
            % R21*a*sin(alpha) + R23*b*cos(alpha) + Cy = 0
            % -> solve equation for alpha
            % with Cy: translation of center of surfboard in y direction

            if R21 ~= 0 && R23 ~= 0 % board lies on water
                A = R21 * a;
                B = R23 * b;
                Cy = center_s(2);
                z1 = ( -1i*Cy + sqrt(-Cy^2+A^2+B^2) ) / ( B+1i*A );
                z2 = ( -1i*Cy - sqrt(-Cy^2+A^2+B^2) ) / ( B+1i*A );
                alpha1 = atan2(imag(z1), real(z1));
                alpha2 = atan2(imag(z2), real(z2));

                % derivative of z1 and z2 with respect to each q and R_board
                dA_dq = a * dR21_dq;
                dB_dq = b * dR23_dq;
                dCy_dq = dcenter_dq(2,:);
                sqrtABC = sqrt(A^2+B^2-Cy^2);
                dz1_dq = 1/(B+1i*A)^2 * ( (B+1i*A) * (  (A*dA_dq+B*dB_dq-Cy*dCy_dq) / sqrtABC - 1i*dCy_dq) - (sqrtABC - 1i*Cy) * (dB_dq+1i*dA_dq) );
                dz2_dq = 1/(B+1i*A)^2 * ( (B+1i*A) * ( -(A*dA_dq+B*dB_dq-Cy*dCy_dq) / sqrtABC - 1i*dCy_dq) + (sqrtABC + 1i*Cy) * (dB_dq+1i*dA_dq) );

                dA_dR_board = a * dR21_dR_board;
                dB_dR_board = b * dR23_dR_board;
                dCy_dR_board = dcenter_dR_board(2,:);
                dz1_dR_board = 1/(B+1i*A)^2 * ( (B+1i*A) * (  (A*dA_dR_board+B*dB_dR_board-Cy*dCy_dR_board) / sqrtABC - 1i*dCy_dR_board) - (sqrtABC - 1i*Cy) * (dB_dR_board+1i*dA_dR_board) );
                dz2_dR_board = 1/(B+1i*A)^2 * ( (B+1i*A) * ( -(A*dA_dR_board+B*dB_dR_board-Cy*dCy_dR_board) / sqrtABC - 1i*dCy_dR_board) + (sqrtABC + 1i*Cy) * (dB_dR_board+1i*dA_dR_board) );

                dA_dp_board = a * 0;
                dB_dp_board = b * 0;
                dCy_dp_board = dcenter_dp_board(2,:);
                dz1_dp_board = 1/(B+1i*A)^2 * ( (B+1i*A) * (  (A*dA_dp_board+B*dB_dp_board-Cy*dCy_dp_board) / sqrtABC - 1i*dCy_dp_board) - (sqrtABC - 1i*Cy) * (dB_dp_board+1i*dA_dp_board) );
                dz2_dp_board = 1/(B+1i*A)^2 * ( (B+1i*A) * ( -(A*dA_dp_board+B*dB_dp_board-Cy*dCy_dp_board) / sqrtABC - 1i*dCy_dp_board) + (sqrtABC + 1i*Cy) * (dB_dp_board+1i*dA_dp_board) );


                % Derivative of alpha1 and alpha2 with respect to each q and R_board
                dalpha1_dq = (real(z1)*imag(dz1_dq) - imag(z1)*real(dz1_dq)) / (real(z1)^2 + imag(z1)^2);
                dalpha2_dq = (real(z2)*imag(dz2_dq) - imag(z2)*real(dz2_dq)) / (real(z2)^2 + imag(z2)^2);
                dalpha1_dR_board = (real(z1)*imag(dz1_dR_board) - imag(z1)*real(dz1_dR_board)) / (real(z1)^2 + imag(z1)^2);
                dalpha2_dR_board = (real(z2)*imag(dz2_dR_board) - imag(z2)*real(dz2_dR_board)) / (real(z2)^2 + imag(z2)^2);
                dalpha1_dp_board = (real(z1)*imag(dz1_dp_board) - imag(z1)*real(dz1_dp_board)) / (real(z1)^2 + imag(z1)^2);
                dalpha2_dp_board = (real(z2)*imag(dz2_dp_board) - imag(z2)*real(dz2_dp_board)) / (real(z2)^2 + imag(z2)^2);


                % Intersection points with translation of center of surfboard (in global coordinate system)
                p_inter1 =  R_board * [a * cos(alpha1); 0; b * sin(alpha1)] + center_s';
                p_inter2 =  R_board * [a * cos(alpha2); 0; b * sin(alpha2)] + center_s';

                % Initialize derivatives of intersection points
                dp_inter1_dq = zeros(3, obj.nDofs);
                dp_inter2_dq = zeros(3, obj.nDofs);

                dp_inter1_dR_board = zeros(3, nStates_R_board);
                dp_inter2_dR_board = zeros(3, nStates_R_board);

                dp_inter1_dp_board = zeros(3, 3);
                dp_inter2_dp_board = zeros(3, 3);

                % Derivative of intersection points with respect to each q
                for j = 1:obj.nDofs
                    dR_board_dq_j = reshape(dR_board_dq(:, j), 3, 3)';

                    % Derivative of ell_intersec_1 with respect to q(j)
                    dp_inter1_dq_j =  dR_board_dq_j * [a * cos(alpha1); 0; b * sin(alpha1)] + ...
                        R_board * [-a * sin(alpha1) * dalpha1_dq(j); 0; b * cos(alpha1) * dalpha1_dq(j)] + ...
                        dcenter_dq(:,j);

                    % Derivative of ell_intersec_2 with respect to q(j)
                    dp_inter2_dq_j =  dR_board_dq_j * [a * cos(alpha2); 0; b * sin(alpha2)] + ...
                        R_board * [-a * sin(alpha2) * dalpha2_dq(j); 0; b * cos(alpha2) * dalpha2_dq(j)] + ...
                        dcenter_dq(:,j);

                    dp_inter1_dq(:,j) = dp_inter1_dq_j;
                    dp_inter2_dq(:,j) = dp_inter2_dq_j;
                end

                % Derivative of intersection points with respect to each R_board
                for j = 1:nStates_R_board
                    dR_board_dR_board_j = reshape(dR_board_dR_board(:, j), 3, 3);

                    % Derivative of ell_intersec_1 with respect to R_board(j) and p_board(j)
                    dp_inter1_dR_board_j =  dR_board_dR_board_j * [a * cos(alpha1); 0; b * sin(alpha1)] + ...
                        R_board * [-a * sin(alpha1) * dalpha1_dR_board(j); 0; b * cos(alpha1) * dalpha1_dR_board(j)] + ...
                        dcenter_dR_board(:,j);

                    % Derivative of ell_intersec_2 with respect to R_board(j) and p_board(j)
                    dp_inter2_dR_board_j =  dR_board_dR_board_j * [a * cos(alpha2); 0; b * sin(alpha2)] + ...
                        R_board * [-a * sin(alpha2) * dalpha2_dR_board(j); 0; b * cos(alpha2) * dalpha2_dR_board(j)] + ...
                        dcenter_dR_board(:,j);

                    dp_inter1_dR_board(:,j) = dp_inter1_dR_board_j;
                    dp_inter2_dR_board(:,j) = dp_inter2_dR_board_j;
                end

                % Derivative of intersection points with respect to each p_board
                for j = 1:3
                    % Derivative of ell_intersec_1 with respect to R_board(j) and p_board(j)
                    dp_inter1_dp_board_j =  0 + ...
                        R_board * [-a * sin(alpha1) * dalpha1_dp_board(j); 0; b * cos(alpha1) * dalpha1_dp_board(j)] + ...
                        dcenter_dp_board(:,j);

                    % Derivative of ell_intersec_2 with respect to R_board(j) and p_board(j)
                    dp_inter2_dp_board_j =  0 + ...
                        R_board * [-a * sin(alpha2) * dalpha2_dp_board(j); 0; b * cos(alpha2) * dalpha2_dp_board(j)] + ...
                        dcenter_dp_board(:,j);

                    dp_inter1_dp_board(:,j) = dp_inter1_dp_board_j;
                    dp_inter2_dp_board(:,j) = dp_inter2_dp_board_j;
                end


                % initialize area under water
                A_water = 0;
                dA_water_dq = zeros(1, obj.nDofs);
                dA_water_dR_board = zeros(1, nStates_R_board);
                dA_water_dp_board = zeros(1, 3);
                dA_water_ddur = 0;

                if round(p_inter1(2),4) <= 0 && round(p_inter2(2),4) <= 0 % intersection point should be on water level or under water

                    % calculate area under water (with translation: y~=0)
                    if round(p_inter1(2),4) == 0 && round(p_inter2(2),4) == 0
                        if round(p_inter1(1),4) ~= round(p_inter2(1),4) && round(p_inter1(3),4) ~= round(p_inter2(3),4)
                            if Cy >= 0 % center of surfboard not inside the water
                                alpha_inter = acos(dot(p_inter1-center_s', p_inter2-center_s') / (norm(p_inter1-center_s') * norm(p_inter2-center_s')));
                                A_ell_part = 0.5*a*b * alpha_inter;      % area of the part of the ellipse with alpha_inter
                                A_triangle = 0.5 * norm(p_inter1-center_s') * norm(p_inter2-center_s') * sin(alpha_inter);  % area triangle from p_inter1 to p_inter2 to center of board

                                A_water = abs(A_ell_part - A_triangle);  % area of surfboard under water

                            else       % center of surfboard inside the water
                                alpha_inter = 2*pi - acos(dot(p_inter1-center_s', p_inter2-center_s') / (norm(p_inter1-center_s') * norm(p_inter2-center_s')));
                                A_ell_part = 0.5*a*b * alpha_inter;      % area of the part of the ellipse with alpha_inter
                                A_triangle = 0.5 * norm(p_inter1-center_s') * norm(p_inter2-center_s') * sin(2*pi-alpha_inter);  % area triangle from p_inter1 to p_inter2 to center of board

                                A_water = A_ell_part + A_triangle;  % area of surfboard under water
                            end

                            u = norm(p_inter1-center_s');
                            v = norm(p_inter2-center_s');
                            if Cy >= 0
                                w = sin(alpha_inter);
                            else
                                w = sin(2*pi-alpha_inter);
                            end
                            dA_water_ddur = 0;

                            v1 = p_inter1-center_s';
                            v2 = p_inter2-center_s';

                            % Derivative of area under water with respect to each q
                            for j = 1:obj.nDofs
                                % calculate dalpha_inter_dq
                                dv1_dq = dp_inter1_dq(:,j) - dcenter_dq(:,j);
                                dv2_dq = dp_inter2_dq(:,j) - dcenter_dq(:,j);
                                m = dot(v1, v2) / (norm(v1) * norm(v2));

                                if Cy >= 0
                                    dalpha_inter_dq_j = - 1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dq,v2)+dot(v1,dv2_dq)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dq)/norm(v1) + norm(v1)*dot(v2,dv2_dq)/norm(v2)) );
                                    dwdq = cos(alpha_inter) * dalpha_inter_dq_j;
                                else
                                    dalpha_inter_dq_j =   1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dq,v2)+dot(v1,dv2_dq)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dq)/norm(v1) + norm(v1)*dot(v2,dv2_dq)/norm(v2)) );
                                    dwdq = - cos(2*pi-alpha_inter) * dalpha_inter_dq_j;
                                end

                                % compute derivatives dudq and dvdq for dA_water_dq
                                dudq = dot(v1,dv1_dq)/norm(v1);
                                dvdq = dot(v2,dv2_dq)/norm(v2);

                                % compute dA_water_dq
                                if Cy >= 0
                                    if A_ell_part >= A_triangle
                                        dA_water_dq(j) = 0.5*a*b * dalpha_inter_dq_j - 0.5 * (dudq*v*w + u*dvdq*w + u*v*dwdq);
                                    else
                                        dA_water_dq(j) = 0.5 * (dudq*v*w + u*dvdq*w + u*v*dwdq)  - 0.5*a*b * dalpha_inter_dq_j;
                                    end
                                else
                                    dA_water_dq(j) = 0.5*a*b * dalpha_inter_dq_j + 0.5 * (dudq*v*w + u*dvdq*w + u*v*dwdq);
                                end
                            end

                            % Derivative of area under water with respect to each R_board
                            for j = 1:nStates_R_board
                                % calculate dalpha_inter_dR_board and dalpha_inter_dp_board
                                dv1_dR_board = dp_inter1_dR_board(:,j) - dcenter_dR_board(:,j);
                                dv2_dR_board = dp_inter2_dR_board(:,j) - dcenter_dR_board(:,j);
                                m = dot(v1, v2) / (norm(v1) * norm(v2));

                                if Cy >= 0
                                    dalpha_inter_dR_board_j = - 1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dR_board,v2)+dot(v1,dv2_dR_board)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dR_board)/norm(v1) + norm(v1)*dot(v2,dv2_dR_board)/norm(v2)) );
                                    dwdR_board = cos(alpha_inter) * dalpha_inter_dR_board_j;
                                else
                                    dalpha_inter_dR_board_j =   1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dR_board,v2)+dot(v1,dv2_dR_board)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dR_board)/norm(v1) + norm(v1)*dot(v2,dv2_dR_board)/norm(v2)) );
                                    dwdR_board = - cos(2*pi-alpha_inter) * dalpha_inter_dR_board_j;
                                end

                                % compute derivatives dudR_board and dvdR_board for dA_water_dR_board
                                % and derivatives dudp_board and dvdp_board for dA_water_dp_board
                                dudR_board = dot(v1,dv1_dR_board)/norm(v1);
                                dvdR_board = dot(v2,dv2_dR_board)/norm(v2);

                                % compute dA_water_dR_board and dA_water_dp_board
                                if Cy >= 0
                                    if A_ell_part >= A_triangle
                                        dA_water_dR_board(j) = 0.5*a*b * dalpha_inter_dR_board_j - 0.5 * (dudR_board*v*w + u*dvdR_board*w + u*v*dwdR_board);
                                    else
                                        dA_water_dR_board(j) = 0.5 * (dudR_board*v*w + u*dvdR_board*w + u*v*dwdR_board)  - 0.5*a*b * dalpha_inter_dR_board_j;
                                    end
                                else
                                    dA_water_dR_board(j) = 0.5*a*b * dalpha_inter_dR_board_j + 0.5 * (dudR_board*v*w + u*dvdR_board*w + u*v*dwdR_board);
                                end
                            end

                            % Derivative of area under water with respect to each p_board
                            for j = 1:3
                                % calculate dalpha_inter_dR_board and dalpha_inter_dp_board
                                dv1_dp_board = dp_inter1_dp_board(:,j) - dcenter_dp_board(:,j);
                                dv2_dp_board = dp_inter2_dp_board(:,j) - dcenter_dp_board(:,j);
                                m = dot(v1, v2) / (norm(v1) * norm(v2));

                                if Cy >= 0
                                    dalpha_inter_dp_board_j = - 1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dp_board,v2)+dot(v1,dv2_dp_board)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dp_board)/norm(v1) + norm(v1)*dot(v2,dv2_dp_board)/norm(v2)) );
                                    dwdp_board = cos(alpha_inter) * dalpha_inter_dp_board_j;
                                else
                                    dalpha_inter_dp_board_j =   1/sqrt(1-m^2) * 1/(norm(v1) * norm(v2))^2 * ( (dot(dv1_dp_board,v2)+dot(v1,dv2_dp_board)) * norm(v1)*norm(v2) - dot(v1,v2) * (norm(v2)*dot(v1,dv1_dp_board)/norm(v1) + norm(v1)*dot(v2,dv2_dp_board)/norm(v2)) );
                                    dwdp_board = - cos(2*pi-alpha_inter) * dalpha_inter_dp_board_j;
                                end

                                % compute derivatives dudR_board and dvdR_board for dA_water_dR_board
                                % and derivatives dudp_board and dvdp_board for dA_water_dp_board
                                dudp_board = dot(v1,dv1_dp_board)/norm(v1);
                                dvdp_board = dot(v2,dv2_dp_board)/norm(v2);

                                % compute dA_water_dR_board and dA_water_dp_board
                                if Cy >= 0
                                    if A_ell_part >= A_triangle
                                        dA_water_dp_board(j) = 0.5*a*b * dalpha_inter_dp_board_j - 0.5 * (dudp_board*v*w + u*dvdp_board*w + u*v*dwdp_board);
                                    else
                                        dA_water_dp_board(j) = 0.5 * (dudp_board*v*w + u*dvdp_board*w + u*v*dwdp_board)  - 0.5*a*b * dalpha_inter_dp_board_j;
                                    end
                                else
                                    dA_water_dp_board(j) = 0.5*a*b * dalpha_inter_dp_board_j + 0.5 * (dudp_board*v*w + u*dvdp_board*w + u*v*dwdp_board);
                                end
                            end
                        else  % round(p_inter1(1),4) == round(p_inter2(1),4) && round(p_inter1(3),4) == round(p_inter2(3),4)
                            A_water = 0;
                            dA_water_dq = zeros(1, obj.nDofs);
                            dA_water_ddur = 0;
                            dA_water_dR_board = zeros(1, nStates_R_board);
                            dA_water_dp_board = zeros(1, 3);
                        end

                    elseif round(p_inter1(2),4) < 0 && round(p_inter2(2),4) < 0
                        A_water = a*b * pi;
                        dA_water_dq = zeros(1, obj.nDofs);
                        dA_water_ddur = 0;
                        dA_water_dR_board = zeros(1, nStates_R_board);
                        dA_water_dp_board = zeros(1, 3);
                    end


                end

            else % R21 == 0 && R23 == 0 -> board lies on water
                p_inter1 = [0; 0; 0];
                p_inter2 = [0; 0; 0];

                dp_inter1_dq = zeros(3, obj.nDofs);
                dp_inter2_dq = zeros(3, obj.nDofs);

                dp_inter1_dR_board = zeros(3, nStates_R_board);
                dp_inter2_dR_board = zeros(3, nStates_R_board);

                dp_inter1_dp_board = zeros(3, 3);
                dp_inter2_dp_board = zeros(3, 3);

                A_water = a*b * pi;
                dA_water_dq = zeros(1, obj.nDofs);
                dA_water_ddur = 0;
                dA_water_dR_board = zeros(1, nStates_R_board);
                dA_water_dp_board = zeros(1, 3);
            end

            %% Water forces
            if R21 ~= 0 && R23 ~= 0 % board lies on water
                % Penetration force
                Fpp_p = 0.5 * rho * cdy_R * v_wave^2 * A_water;
                Fpp_s = Sw * A_water;
                Fpp_l = Sz * A_water;

                % TODO: derivatives of penetration force of prev values:
                % dFpp_l_prev_dq, ...

                % Derivatives of forces with respect to each q, dur R_board and p_board
                dFpp_p_dq = 0.5 * rho * v_wave^2 * (cdy_R_dq(:) * A_water + cdy_R * dA_water_dq);   % = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dq
                dFpp_s_dq = Sw * dA_water_dq + dSw_dq' * A_water;    % = Sw * dA_water_dq
                dFpp_l_dq = Sz * dA_water_dq + dSz_dq' * A_water;
                dFpp_l_ddur = Sz * dA_water_ddur + dSz_ddur * A_water;

                dFpp_p_dR_board = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dR_board;
                dFpp_s_dR_board = Sw * dA_water_dR_board;
                dFpp_l_dR_board = Sz * dA_water_dR_board + dSz_dR_board' * A_water;
                dFpp_p_dp_board = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dp_board;
                dFpp_s_dp_board = Sw * dA_water_dp_board;
                dFpp_l_dp_board = Sz * dA_water_dp_board + dSz_dp_board' * A_water;

            else
                % Penetration force
                Fpp_p = 0.5 * rho * cdy_R * v_wave^2 * A_water;
                Fpp_s = Sw * 0;
                Fpp_l = Sz * 0;

                % derivatives
                dFpp_p_dq = 0.5 * rho * v_wave^2 * (cdy_R_dq(:) * A_water + cdy_R * dA_water_dq);   % = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dq
                dFpp_s_dq = zeros(1, obj.nDofs);
                dFpp_l_dq = zeros(1, obj.nDofs);
                dFpp_l_ddur = 0;

                dFpp_p_dR_board = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dR_board;
                dFpp_s_dR_board = zeros(1, nStates_R_board);
                dFpp_l_dR_board = zeros(1, nStates_R_board);
                dFpp_p_dp_board = 0.5 * rho * v_wave^2 * cdy_R * dA_water_dp_board;
                dFpp_s_dp_board = zeros(1, nStates_p_board);
                dFpp_l_dp_board = zeros(1, nStates_p_board);
            end

            % Forces dependet on rotation of rear foot calcaneus
            rot_Forces = R_board * [Fpp_s; Fpp_p; Fpp_l]; % Flow of wave in negative x-direction

            %% Rotated foreces
            % in y direction
            Fpp_y  = rot_Forces(2) / (bodyweight + board_weight);
            dFpp_y_dq(1,:) = (R_board(2,1) * dFpp_s_dq(:)' + dR_board_dq(4,:) * Fpp_s + R_board(2,2) * dFpp_p_dq(:)' + dR_board_dq(5,:) * Fpp_p + R_board(2,3) * dFpp_l_dq(:)' + dR_board_dq(6,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_y_ddur(1,:) = ( R_board(2,3) * dFpp_l_ddur(:)') / (bodyweight + board_weight);

            dFpp_y_dR_board(1,:) = (R_board(2,1) * dFpp_s_dR_board(:)' + dR_board_dR_board(2,:) * Fpp_s + R_board(2,2) * dFpp_p_dR_board(:)' + dR_board_dR_board(5,:) * Fpp_p + R_board(2,3) * dFpp_l_dR_board(:)' + dR_board_dR_board(8,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_y_dp_board(1,:) = (R_board(2,1) * dFpp_s_dp_board(:)' + 0 + R_board(2,2) * dFpp_p_dp_board(:)' + 0 + R_board(2,3) * dFpp_l_dp_board(:)' + 0) / (bodyweight + board_weight);

            % in z direction
            Fpp_z  = rot_Forces(3) / (bodyweight + board_weight);
            dFpp_z_dq(1,:) = (R_board(3,1) * dFpp_s_dq(:)' + dR_board_dq(7,:) * Fpp_s + R_board(3,2) * dFpp_p_dq(:)' + dR_board_dq(8,:) * Fpp_p + R_board(3,3) * dFpp_l_dq(:)' + dR_board_dq(9,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_z_ddur(1,:) = (R_board(3,3) * dFpp_l_ddur(:)') / (bodyweight + board_weight);

            dFpp_z_dR_board(1,:) = (R_board(3,1) * dFpp_s_dR_board(:)' + dR_board_dR_board(3,:) * Fpp_s + R_board(3,2) * dFpp_p_dR_board(:)' + dR_board_dR_board(6,:) * Fpp_p + R_board(3,3) * dFpp_l_dR_board(:)' + dR_board_dR_board(9,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_z_dp_board(1,:) = (R_board(3,1) * dFpp_s_dp_board(:)' + 0 + R_board(3,2) * dFpp_p_dp_board(:)' + 0 + R_board(3,3) * dFpp_l_dp_board(:)' + 0) / (bodyweight + board_weight);

            % in x direction
            Fpp_x  = rot_Forces(1)  / (bodyweight + board_weight);
            dFpp_x_dq(1,:) = (R_board(1,1) * dFpp_s_dq(:)' + dR_board_dq(1,:) * Fpp_s + R_board(1,2) * dFpp_p_dq(:)' + dR_board_dq(2,:) * Fpp_p + R_board(1,3) * dFpp_l_dq(:)' + dR_board_dq(3,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_x_ddur(1,:) = (R_board(1,3) * dFpp_l_ddur(:)') / (bodyweight + board_weight);

            dFpp_x_dR_board(1,:) = (R_board(1,1) * dFpp_s_dR_board(:)' + dR_board_dR_board(1,:) * Fpp_s + R_board(1,2) * dFpp_p_dR_board(:)' + dR_board_dR_board(4,:) * Fpp_p + R_board(1,3) * dFpp_l_dR_board(:)' + dR_board_dR_board(7,:) * Fpp_l) / (bodyweight + board_weight);
            dFpp_x_dp_board(1,:) = (R_board(1,1) * dFpp_s_dp_board(:)' + 0 + R_board(1,2) * dFpp_p_dp_board(:)' + 0 + R_board(1,3) * dFpp_l_dp_board(:)' + 0) / (bodyweight + board_weight);


            Fpp_y = real(Fpp_y);
            dFpp_y_dq = real(dFpp_y_dq);
            dFpp_y_ddur = real(dFpp_y_ddur);
            Fpp_z = real(Fpp_z);
            dFpp_z_dq = real(dFpp_z_dq);
            dFpp_z_ddur = real(dFpp_z_ddur);
            Fpp_x = real(Fpp_x);
            dFpp_x_dq = real(dFpp_x_dq);
            dFpp_x_ddur = real(dFpp_x_ddur);

            dFpp_y_dR_board = real(dFpp_y_dR_board);
            dFpp_z_dR_board = real(dFpp_z_dR_board);
            dFpp_x_dR_board = real(dFpp_x_dR_board);
            dFpp_y_dp_board = real(dFpp_y_dp_board);
            dFpp_z_dp_board = real(dFpp_z_dp_board);
            dFpp_x_dp_board = real(dFpp_x_dp_board);

            dFpp_x_prev_dq = zeros(1, obj.nDofs);
            dFpp_y_prev_dq = zeros(1, obj.nDofs);
            dFpp_z_prev_dq = zeros(1, obj.nDofs);

            if ~isempty(find(~isfinite(dFpp_y_dR_board(:)), 1))
                warning('Non-finite values found in jacibian');
                keyboard
            end


            %-----------------------
            % hard coding (for testing)
            % Fpp_y = 1;  % in BW
            % dFpp_y_dq = zeros(1, obj.nDofs);
            % dFpp_y_ddur = 0;
            % Fpp_z = 0;
            % dFpp_z_dq = zeros(1, obj.nDofs);
            % dFpp_z_ddur = 0;
            % Fpp_x = 0;
            % dFpp_x_dq = zeros(1, obj.nDofs);
            % dFpp_x_ddur = 0;
            %
            % dFpp_y_dR_board = zeros(1, 3);
            % dFpp_z_dR_board = zeros(1, 3);
            % dFpp_x_dR_board = zeros(1, 3);
            % dFpp_y_dp_board = zeros(1, 3);
            % dFpp_z_dp_board = zeros(1, 3);
            % dFpp_x_dp_board = zeros(1, 3);
            %
            % dFpp_x_prev_dq = zeros(1, obj.nDofs);
            % dFpp_y_prev_dq = zeros(1, obj.nDofs);
            % dFpp_z_prev_dq = zeros(1, obj.nDofs);
            %-----------------------


            %% focus and rotation point for moment acting on board
            % focus of area under water
            pf_x = 1/3 * (p_deep(1) + p_inter1(1) + p_inter2(1));
            pf_y = 1/3 * (p_deep(2) + p_inter1(2) + p_inter2(2));
            pf_z = 1/3 * (p_deep(3) + p_inter1(3) + p_inter2(3));
            p_focus = [pf_x; pf_y; pf_z];

            % rotation point
            p_rot = p_inter2 + 1/2 * (p_inter1 - p_inter2);

            % derivatives
            dp_focus_dq = 1/3 * (dp_deep_dq + dp_inter1_dq + dp_inter2_dq);
            dp_focus_dR_board = 1/3 * (dp_deep_dR_board + dp_inter1_dR_board + dp_inter2_dR_board);
            dp_focus_dp_board = 1/3 * (dp_deep_dp_board + dp_inter1_dp_board + dp_inter2_dp_board);

            dp_rot_dq = dp_inter2_dq + 1/2 * (dp_inter1_dq - dp_inter2_dq);
            dp_rot_dR_board = dp_inter2_dR_board + 1/2 * (dp_inter1_dR_board - dp_inter2_dR_board);
            dp_rot_dp_board = dp_inter2_dp_board + 1/2 * (dp_inter1_dp_board - dp_inter2_dp_board);


            %------------------------
            % hard coding
            % p_focus = [0; 0; 0];
            % p_rot = [0; 0; 0];
            %
            % dp_focus_dq = zeros(3, obj.nDofs);
            % dp_focus_dR_board = zeros(3, 3);
            % dp_focus_dp_board = zeros(3, 3);
            %
            % dp_rot_dq = zeros(3, obj.nDofs);
            % dp_rot_dR_board = zeros(3, 3);
            % dp_rot_dp_board = zeros(3, 3);
            %------------------------

        end

        %======================================================================
        %> @brief Function to compute contact forces at each CP
        %>
        %> @details
        %> Calculation of contact forces at each CP
        %> (similar to calculations in contactSurfboardConstraint)
        %>
        %> @param   obj                 Gait3d class object
        %> @param   x                   Double array: State of the model (Gait3d.nStates x 1)
        %> @param   x_prev              Double array: previous State of the model (Gait3d.nStates x 1)
        %> @param   x_surf              Double array: surf states  (6 x 1)
        %> @param   x_surf_prev         Double array: previous surf states (6 x 1)
        %> @param   numNodes            Double: number of notes
        %> @param   dur                 Double: duration
        %>
        %> @retval  f5_global           Double: contact force at each CP in x direction
        %> @retval	f4_global           Double: contact force at each CP in y direction
        %> @retval	f6_global           Double: contact force at each CP in z direction
        %======================================================================
        function [f5_global, f4_global, f6_global] = getCPForces(obj, x, x_prev, x_surf, x_surf_prev, numNodes, dur)

            Ncontactpoints = obj.nCPs;

            % bodyweight of the surfer
            bodyweight = obj.bodymass * -obj.gravity(2);
            board_weight = obj.surfboard.boardParameters.mass * -obj.gravity(2);

            % Parameter for penetration-based ground contact model
            k = 100 * bodyweight;   % stiffness [m^(-1)]
            b_damp = 0.75;          % damping constant [s m^(-1)]
            yc0 = 0.001;            % transition region [m] between contact and no contact
            mue_k = 1;              % kinetic friction coefficient
            xc0_dot = 1e-2;         % small velocitiy parameter [m s^(-1)]
            zc0_dot = 1e-2;         % small velocitiy parameter [m s^(-1)]

            for i = 1:Ncontactpoints
                % Indices for force at CP (xc, yc, zc)
                idxCPx(i) = obj.idxForward(i+1);
                idxCPy(i) = obj.idxUpward(i+1);
                idxCPz(i) = obj.idxSideward(i+1);

                % position of CPs
                xc(i) = x(idxCPx(i));
                yc(i) = x(idxCPy(i));
                zc(i) = x(idxCPz(i));
                % previous position of CPs
                xc_prev(i) = x_prev(idxCPx(i));
                yc_prev(i) = x_prev(idxCPy(i));
                zc_prev(i) = x_prev(idxCPz(i));

                [p_CP_surf] = obj.getSurfCoordinates(x, x_surf, [xc(i); yc(i); zc(i)]);
                [p_CP_surf_prev] = obj.getSurfCoordinates(x_prev, x_surf_prev, [xc_prev(i); yc_prev(i); zc_prev(i)]);

                % position of CPs with calculated surf coodinates
                xc_surf(i) = p_CP_surf(1);
                yc_surf(i) = p_CP_surf(2);
                zc_surf(i) = p_CP_surf(3);

                % previous position of CPs with calculated surf coodinates
                xc_surf_prev(i) = p_CP_surf_prev(1);
                yc_surf_prev(i) = p_CP_surf_prev(2);
                zc_surf_prev(i) = p_CP_surf_prev(3);

                % derivatives: velocity of CP
                xcdot_surf(i) = ( xc_surf(i) - xc_surf_prev(i) ) ./ (dur / numNodes);
                ycdot_surf(i) = ( yc_surf(i) - yc_surf_prev(i) ) ./ (dur / numNodes);
                zcdot_surf(i) = ( zc_surf(i) - zc_surf_prev(i) ) ./ (dur / numNodes);

                % calculate force between CPs and surfboard
                f4_surf(i) = - ( k * 0.5 * (yc_surf(i) - sqrt(yc_surf(i).^2 + yc0^2)) .* (1 - b_damp.*ycdot_surf(i)) ) / (bodyweight+board_weight);
                f5_surf(i) = ( - mue_k * f4_surf(i) .* xcdot_surf(i) ./ sqrt(xcdot_surf(i).^2 + xc0_dot^2) ) / (bodyweight+board_weight);
                f6_surf(i) = ( - mue_k * f4_surf(i) .* zcdot_surf(i) ./ sqrt(zcdot_surf(i).^2 + zc0_dot^2) ) / (bodyweight+board_weight);


                % orientation of surfboard
                [R_board_3x3] = obj.getBoardOrientation(x_surf);

                % global coordinates of f4, f5, f6
                fBoard_global = R_board_3x3 * [f5_surf(i); f4_surf(i); f6_surf(i)];

                f5_global(i) = fBoard_global(1) ;  % Fx
                f4_global(i) = fBoard_global(2) ;  % Fy
                f6_global(i) = fBoard_global(3) ;  % Fz

            end

        end


    end

    methods

        %======================================================================
        %> @brief Function to show model as stick figure
        %>
        %> @param   obj              Gait3d class object
        %> @param   x                Double matrice: State vector of model for n time points (Gait3d.nStates x n)
        %> @param   x_surf           Double matrice: Surf state vector of model for n time points (6 x n)
        %> @param   range            (optional) Double matrice: Defining the range of the figure
        %>                           with [xmin, xmax; ymin, ymax, zmin, zmax]. (3 x 2)
        %>                           (default: [pelvisX-1, pelvisX+1; -0.2, 2, pelvisZ-1, pelvisZ+1])
        %> @param   plotFeet         (optional) Integer: Defines if and how the feet are plotted (default: 0)
        %>                           - 0: Toe segments are not plotted,
        %>                           - 1: Toe segments are plotted using double the center of mass in x direction,
        %>                           - 2: Feet segments are plotted using the predefined position of the CPs. In future,
        %>                                we could think of using the simulated positions saved in the states.
        %> @param   plotGRF          (optional) Bool: If true, it plots arrows for the GRFs (default: 0)
        %> @param   plotCPs          (optional) Bool: If true, it plots spheres for the CPs (default: 0)
        %> @param   plotJointCOSYs   (optional) Bool: If true, it plots the coordinate systems of the joints (default: 0)
        %> @param   plotSurfBoard    (optional) Bool: If true, it plots the surfboard attachesd to rear calcaneus (default: 0)
        %> @param   az               (optional) Double: Azimuth for the view of the figure (view(az, el)). (default: 90)
        %> @param   el               (optional) Double: Elevation for the view of the figure (view(az, el)). (default: 0)
        %======================================================================
        function showStick(obj,x, x_surf, range, plotFeet, plotGRF, plotCPs, plotJointCOSYs, plotSurfBoard, az, el)
            if nargin < 10
                az = 125;
            end
            if nargin < 11
                el = 30;
            end

            % make coordinates for a 1 cm radius sphere
            [xs,ys,zs] = sphere(10);
            xs = xs*0.01;
            ys = ys*0.01;
            zs = zs*0.01;

            % define lines or polygons to draw the segments
            if ~strcmp(obj.osim.name, 'gait14dof22musc') && ~strcmp(obj.osim.name, 'gait14dof22musc and Pelvis Rotation-Obliquity-Tilt Sequence')
                % all our usual 3D models
                polygons = {   ...
                    [obj.joints.location(12,:);	obj.joints.location(7,:); obj.joints.location(2,:); obj.joints.location(12,:)]; ...	% pelvis
                    [0 0 0; obj.joints.t1_coefs(3,5) obj.joints.t2_coefs(3,5) 0.0]; ...	% right femur
                    [0 0 0;	obj.joints.location(4,:)]; ...										% right shank
                    []; ...																		% right talus
                    [0 0 0;	obj.joints.location(6,:)]; ...										% right calcaneus
                    []; ...																		% right toes
                    [0 0 0; obj.joints.t1_coefs(8,5) obj.joints.t2_coefs(8,5) 0.0]; ...	% left femur
                    [0 0 0;	obj.joints.location(9,:)]; ...										% left shank
                    []; ...																		% left talus
                    [0 0 0;	obj.joints.location(11,:)]; ...										% left calcaneus
                    []; ...																		% left toes
                    [0 0 0; obj.joints.location(13,:); obj.joints.location(17,:); 0 0 0]; ...	% torso
                    [0 0 0;	obj.joints.location(14,:)]; ...										% right humerus
                    [0 0 0;	obj.joints.location(15,:)]; ...										% right ulna
                    [0 0 0;	obj.joints.location(16,:)]; ...										% right radius
                    []; ...																		% right hand
                    [0 0 0;	obj.joints.location(18,:)]; ...										% left humerus
                    [0 0 0;	obj.joints.location(19,:)]; ...										% left ulna
                    [0 0 0;	obj.joints.location(20,:)]; ...										% left radius
                    []; ...																		% left hand
                    };
                colors_ploygons = {'k', 'r', 'r', 'r', 'r', 'r', 'b', 'b', 'b', 'b', 'b', 'k', 'r', 'r', 'r', 'r', 'b', 'b', 'b', 'b'};
            else
                % model used for NeuIPS challenge 2019
                polygons = {   ...
                    [obj.joints.location(12,:);	obj.joints.location(7,:); obj.joints.location(2,:); obj.joints.location(12,:)]; ...	% pelvis
                    [0 0 0; obj.joints.t1_coefs(3,5) obj.joints.t2_coefs(3,5) 0.0]; ...	        % right femur
                    [0 0 0;	obj.joints.location(4,:)]; ...										% right shank
                    [0 0 0;	obj.joints.location(5,:)]; ...		     							% right talus
                    [0 0 0;	obj.joints.location(6,:)]; ...										% right calcaneus
                    []; ...																		% right toes
                    [0 0 0; obj.joints.t1_coefs(8,5) obj.joints.t2_coefs(8,5) 0.0]; ...         % left femur
                    [0 0 0;	obj.joints.location(9,:)]; ...										% left shank
                    [0 0 0;	obj.joints.location(10,:)]; ...			     						% left talus
                    [0 0 0;	obj.joints.location(11,:)]; ...										% left calcaneus
                    []; ...																		% left toes
                    [0 0 0; obj.joints.location(13,:)]; ...	                                    % torso
                    [] ...																		% head
                    };
                colors_ploygons = {'k', 'r', 'r', 'r', 'r', 'r', 'b', 'b', 'b', 'b', 'b', 'k', 'k'};

            end

            % get range of figures
            if nargin > 3 && size(range, 1) == 3 && size(range, 2) == 2
                xrange = range(1, :);
                yrange = range(2, :);
                zrange = range(3, :);
            else
                idxPelvisX = obj.extractState('q', 'pelvis_tx');
                idxPelvisZ = obj.extractState('q', 'pelvis_tz');
                xrange = [min(x(idxPelvisX,:))-1  , max(x(idxPelvisX,:))+1];
                yrange = [-1, 2];
                zrange = [min(x(idxPelvisZ,:))-3  , max(x(idxPelvisZ,:))+3];
                % xrange = [min(x(idxPelvisX,:))-1.5  , max(x(idxPelvisX,:))+1.5];
                % yrange = [-0.2, 2];
                % zrange = [min(x(idxPelvisZ,:))-1.5  , max(x(idxPelvisZ,:))+1.5];
            end

            % plot the ground
            %             [xrange, groundY, zrange] = obj.applySlope(xrange, [0 , 0], zrange);
            %
            %             yrange = yrange + sort(groundY);
            %
            %             fill3([zrange(1), zrange(2), zrange(2), zrange(1)], ... % sidewards
            %                   [xrange(1), xrange(1), xrange(2), xrange(2)], ... % forwards
            %                   [groundY(1), groundY(1), groundY(2), groundY(2)], ... % upwards
            %                   [0.5, 0.5, 0.5], 'EdgeColor', [0.5, 0.5, 0.5]);



            % DONT plot the ground

            fill3([zrange(1), zrange(2), zrange(2), zrange(1)], ... % sidewards
                [xrange(1), xrange(1), xrange(2), xrange(2)], ... % forwards
                [0, 0, 0, 0], ...                                 % upwards
                [1, 1, 1], 'EdgeColor', [1, 1, 1], 'FaceAlpha', 0);
            % [0.5, 0.5, 0.5], 'EdgeColor', [0.5, 0.5, 0.5]);

            % plot the stick figure
            hold on;
            for iTime = 1 : size(x,2)
                % run the forward kinematics
                fk = obj.getFkin(x(1:obj.nDofs, iTime));
                fk = reshape(fk, 12, obj.nSegments-1);			% forward kinematics output from MEX function does not have ground


                %O_SB = obj.getSurfCoordinates(x, x_surf);
                %R_SB = obj.getBoardOrientation(x, x_surf);

                for i=1:obj.nSegments-1

                    O = fk(1:3,i);							% position of origin
                    R = reshape(fk(4:12,i)',3,3)';			% rotation matrix



                    % draw the XYZ axes of the 18 segments in red, green, blue
                    if nargin > 7 && plotJointCOSYs
                        axislength = 0.1;
                        X = O + axislength*R(:,1);				% end of X axis
                        Y = O + axislength*R(:,2);				% end of Y axis
                        Z = O + axislength*R(:,3);				% end of Z axis
                        % lot ZXY as XYZ so Y will be up in the Matlab Window
                        plot3([O(3) X(3)],[O(1) X(1)],[O(2) X(2)],'r','LineWidth',2)	% show X axis
                        plot3([O(3) Y(3)],[O(1) Y(1)],[O(2) Y(2)],'g','LineWidth',2)	% show Y axis
                        plot3([O(3) Z(3)],[O(1) Z(1)],[O(2) Z(2)],'b','LineWidth',2)	% show Z axis
                    end

                    % Get polygon coordinates
                    p = polygons{i}';

                    % Adapt polygon if feet should be plotted
                    if nargin > 4 && plotFeet == 1
                        % Toe segments are plotted using double the center of mass in x direction
                        if ismember(obj.segments.Properties.RowNames{i+1}, {'toes_r', 'toes_l'})
                            p = [0 0 0;	2*obj.segments.mass_center(i+1, 1),0,0]';
                        end

                    elseif nargin > 4 && plotFeet == 2
                        % Feet segments are plotted using the CPs
                        if ismember(obj.segments.Properties.RowNames{i+1}, {'calcn_r', 'toes_r', 'calcn_l', 'toes_l'})
                            p = obj.CPs.position(obj.CPs.segmentindex==i+1, :)';
                            p = p(:, [1, 3, 4, 2]); %> @todo: Order of CPs should not be hard coded!
                        end
                    end

                    % Draw each segment a black line or polygon
                    % ->transform polygon coordinates to global, and plot it
                    np = size(p,2);
                    if (np>0)
                        pg = repmat(O,1,np) + R*p;
                        fill3(pg(3,:),pg(1,:),pg(2,:),'k', 'edgecolor', colors_ploygons{i});
                    end

                end

                % get the ground reaction forces and plot them
                if nargin > 5 && plotGRF
                    grf = obj.getGRF(x(:, iTime));

                    % orientation of surfboard
                    [R_board, ~, ~, ~, ~, ~] = obj.getBoardOrientation(x_surf);

                    nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
                    nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

                    % position of rear calcn on surfboard
                    p_board_calc = x_surf(strcmp('p_board', obj.surfboard.states.type));

                    if strcmp(obj.surfboard.curRearFoot, 'left')
                        p_calcnRear_local = [-1, -1, -1] .* obj.surfboard.center_board_foot;   % [1, -1, 1]  [-1, -1, -1]
                    elseif strcmp(obj.surfboard.curRearFoot, 'right')
                        p_calcnRear_local = [-1, -1, 1] .* obj.surfboard.center_board_foot;   % [-1, -1, 1]
                    end
                    p_calcnRear_local(2) = 0; % board is assumend to be 2D
                    p_centerBoard_global = p_board_calc - R_board * p_calcnRear_local';

                    p_Board = x_surf(strcmp(obj.surfboard.states.type, 'p_board'));

                    % index of calcn of rear foot
                    if strcmp(obj.surfboard.curRearFoot, 'left')
                        no_calcnRear = find(strcmp(obj.segments.Properties.RowNames, 'calcn_l'));
                        no_calcnFront = find(strcmp(obj.segments.Properties.RowNames, 'calcn_r'));
                    elseif strcmp(obj.surfboard.curRearFoot, 'right')
                        no_calcnRear = find(strcmp(obj.segments.Properties.RowNames, 'calcn_r'));
                        no_calcnFront = find(strcmp(obj.segments.Properties.RowNames, 'calcn_l'));
                    end

                    % position of calcn of rear foot
                    [FK, dFKdq]= obj.getFkin(x(1:obj.nDofs));
                    p_calcnRear = FK((no_calcnRear-2)*12 + (1:3));
                    p_calcnFront = FK((no_calcnFront-2)*12 + (1:3));

                    distCalc = p_calcnFront - p_Board;
                    x_surf_p = [0, p_Board(2), 0];

                    [CoP_r, CoP_l] = obj.getCoP(grf);%, x_surf_p, R_board);
                    Gait3d.plotgrf(grf(1:3), CoP_r, 'r');  % right side GRF vector
                    Gait3d.plotgrf(grf(7:9), CoP_l, 'b');  % left side GRF vector
                end

                % plot the contact points as spheres
                if nargin > 6 && plotCPs
                    for i = 1 : obj.nCPs
                        curName = obj.CPs.Properties.RowNames{i};
                        xc = xs + x(obj.extractState('xc', curName), iTime);
                        yc = ys + x(obj.extractState('yc', curName), iTime);
                        zc = zs + x(obj.extractState('zc', curName), iTime);
                        %[xc, yc, zc] = obj.applySlope(xc, yc, zc);
                        if endsWith(curName, '_r') % right leg
                            cpColor = [1, 0, 0]; % see colors of polygons
                        elseif endsWith(curName, '_l') % left leg
                            cpColor = [0, 0, 1]; % see colors of polygons
                        else % unknown segment
                            cpColor = [0, 0, 0]; % see colors of polygons for other segment
                        end
                        surf(zc,xc,yc,'FaceColor',cpColor, 'EdgeColor', 'none');
                    end
                end

                if nargin > 7 && plotSurfBoard
                    rearFoot = obj.surfboard.curRearFoot;
                    center_board_foot = obj.surfboard.center_board_foot;
                    b = obj.surfboard.boardParameters.b;
                    a = obj.surfboard.boardParameters.a;
                    h = obj.surfboard.boardParameters.h;

                    Ncontactpoints = obj.nCPs;

                    for iTime = 1 : size(x,2)
                        % orientation of surfboard
                        [R_board, ~, ~, ~, ~, ~] = obj.getBoardOrientation(x_surf);

                        % nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
                        % nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

                        % position of rear calcn on surfboard
                        p_board_calc = x_surf(strcmp('p_board', obj.surfboard.states.type));

                        if strcmp(obj.surfboard.curRearFoot, 'left')
                            p_calcnRear_local = [-1, -1, -1] .* obj.surfboard.center_board_foot;   % [1, -1, 1]  [-1, -1, -1]
                        elseif strcmp(obj.surfboard.curRearFoot, 'right')
                            p_calcnRear_local = [-1, -1, 1] .* obj.surfboard.center_board_foot;   % [-1, -1, 1]
                        end
                        p_calcnRear_local(2) = 0; % board is assumend to be 2D
                        p_centerBoard_global = p_board_calc - R_board * p_calcnRear_local';

                        surf(zs+p_centerBoard_global(3), xs+p_centerBoard_global(1), ys+p_centerBoard_global(2), 'FaceColor', [0, 0, 0], 'EdgeColor','none');
                        surf(zs+p_board_calc(3), xs+p_board_calc(1), ys+p_board_calc(2), 'FaceColor', [1, 0, 0], 'EdgeColor','none');

                        plot3(p_centerBoard_global(3), p_centerBoard_global(1), p_centerBoard_global(2), 'r');%'FaceColor', 'r', 'EdgeColor','none');


                        U = R_board(3,2);
                        V = R_board(1,2);
                        W = R_board(2,2);

                        quiver3(p_board_calc(3), p_board_calc(1), p_board_calc(2), U, V, W);  % TODO: delete vector

                        t_board = 0:0.01:2*pi;
                        board_ell = [a*cos(t_board); 0*ones(size(t_board)); b*sin(t_board)];  % surf coordinates

                        board_ell = R_board * board_ell;  % global coordinates
                        x_board = board_ell(1,:) + p_centerBoard_global(1);
                        y_board = board_ell(2,:) + p_centerBoard_global(2);
                        z_board = board_ell(3,:) + p_centerBoard_global(3);

                        board = [x_board; y_board; z_board];

                        plot3(board(3,:), board(1,:), board(2,:), 'c');


                    end
                end

            end

            % finish the plot
            grid on; box on;
            xlabel('Z');
            ylabel('X');
            zlabel('Y');

            axis equal
            ylim(xrange);
            xlim(zrange);
            zlim(yrange);
            view(az, el);
            hold off;

        end
    end

    methods (Access = protected)

        %======================================================================
        %> @brief Function defining Gait3d.idxSymmetry
        %>
        %> @param   obj     Gait3d class object
        %======================================================================
        function update_idxSymmetry(obj)  % not used?

            % Set idxSymmetry to []

        end



        %======================================================================
        %> @brief Function to initialize the surfboard
        %>
        %> @details
        %> Initialialize surfboard as a 2D ellipse in space
        %>
        %> @param   obj     Gait3d class object
        %======================================================================
        function initSurfboard(obj)

            % read excel file with parameters for surfboard and water contact
            parameter = xlsread(obj.surfboard.parameterfile,'','','basic');

            idxParamSections = [];
            nrows = 1;
            label = parameter(nrows, 1);

            while label ~= 999
                if label >= 1
                    idxParamSections = [idxParamSections, nrows];
                end
                nrows = nrows + 1;
                label = parameter(nrows, 1);
            end

            % surfboard parameters
            obj.surfboard.boardParameters.mass    = parameter(idxParamSections(1)+3, 2);
            obj.surfboard.boardParameters.inertia = [parameter(idxParamSections(1)+3, 3), 0, 0; ...
                0, parameter(idxParamSections(1)+3, 4), 0; ...
                0, 0, parameter(idxParamSections(1)+3, 5)];
            obj.surfboard.boardParameters.COM     = [parameter(idxParamSections(1)+3, 6), ...
                parameter(idxParamSections(1)+3, 7), ...
                parameter(idxParamSections(1)+3, 8)];
            obj.surfboard.boardParameters.a       = parameter(idxParamSections(1)+3, 9);
            obj.surfboard.boardParameters.b       = parameter(idxParamSections(1)+3, 10);
            obj.surfboard.boardParameters.h       = parameter(idxParamSections(1)+3, 11);

            % board-water contact parameters
            obj.surfboard.waterContactParameters.rho      = parameter(idxParamSections(2)+3, 2);
            obj.surfboard.waterContactParameters.cDx      = parameter(idxParamSections(2)+3, 3);
            obj.surfboard.waterContactParameters.cDz      = parameter(idxParamSections(2)+3, 4);
            obj.surfboard.waterContactParameters.cLy      = parameter(idxParamSections(2)+3, 5);
            obj.surfboard.waterContactParameters.Q        = parameter(idxParamSections(2)+3, 6);
            obj.surfboard.waterContactParameters.bWave    = parameter(idxParamSections(2)+3, 7);
            obj.surfboard.waterContactParameters.dWave    = parameter(idxParamSections(2)+3, 8);

            % initial parameters
            % obj.surfboard.gravity   = [0, parameter(idxParamSections(3)+3, 2), 0];
            obj.surfboard.airDrag   = parameter(idxParamSections(3)+3, 3);
            obj.surfboard.wind      = parameter(idxParamSections(3)+3, 4);
            obj.surfboard.slope     = parameter(idxParamSections(3)+3, 5);

            % apply slope of 20°
            [obj.gravity(1), obj.gravity(2), obj.gravity(3)] = obj.applySlope(obj.gravity(1), obj.gravity(2), obj.gravity(3));



            % foot-board contact parameters
            obj.surfboard.center_board_foot = [parameter(idxParamSections(3)+3, 6), ...
                parameter(idxParamSections(3)+3, 7), ...
                parameter(idxParamSections(3)+3, 8)];


            %% Create a segment for the surfboard (not used!)
            boardName = 'surfboard';
            boardMass = obj.surfboard.boardParameters.mass;
            boardMassCenter = obj.surfboard.boardParameters.COM;
            boardInertia = obj.surfboard.boardParameters.inertia;
            if strcmp(obj.surfboard.curRearFoot, 'right')
                boardParentJoint = 'calcn_r';
            elseif strcmp(obj.surfboard.curRearFoot, 'left')
                boardParentJoint = 'calcn_l';
            end

            newSegment = {boardMass, boardMassCenter, boardInertia, boardParentJoint};

            obj.surfboard.segments = obj.segments;
            obj.surfboard.segments(boardName,:) = newSegment;

            % not used because of complications with MEX
            %             obj.segments = obj.surfboard.segments;



            %% Create weld joint between surfboard and rear calcn (not used)
            if strcmp(obj.surfboard.curRearFoot, 'right')
                jointName = 'board_calcn_r_joint';
                jointParentSegment = 'calcn_r';
            elseif strcmp(obj.surfboard.curRearFoot, 'left')
                jointName = 'board_calcn_l_joint';
                jointParentSegment = 'calcn_l';
            end
            jointLocation = [0, 0, 0];
            jointOrientation = [0, 0, 0];
            jointSegment = 'surfboard';

            % rotations of WeldJoint
            r1_axis = nan(1, 3);
            r1_coefs = nan(1, 5);
            r2_axis = nan(1, 3);
            r2_coefs = nan(1, 5);
            r3_axis = nan(1, 3);
            r3_coefs = nan(1, 5);
            % translations of WeldJoint
            t1_axis = nan(1, 3);
            t1_coefs = nan(1, 5);
            t2_axis = nan(1, 3);
            t2_coefs = nan(1, 5);
            t3_axis = nan(1, 3);
            t3_coefs = nan(1, 5);

            newJoint = {jointLocation, jointOrientation, r1_axis, r1_coefs, r2_axis, r2_coefs, ...
                r3_axis, r3_coefs, t1_axis, t1_coefs, t2_axis, t2_coefs, t3_axis, t3_coefs, ...
                jointParentSegment, jointSegment};

            obj.surfboard.joints = obj.joints;
            obj.surfboard.joints(jointName,:) = newJoint;

            % not used because of complications with MEX
            %             obj.joints = obj.surfboard.joints;


        end


        %======================================================================
        %> @brief Function to create a surf state vector
        %>
        %> @details
        %> Function to create a surf state vector which describes the
        %> surfboard's orientation and position (of the rear calc on the board
        %> Table lists type, name, xmin, xmax and xneutral
        %>
        %>
        %> @param   obj     Gait3d class object
        %======================================================================
        function update_statesSurfboard(obj)
            type = {};
            name = {};
            xmin = [];
            xmax = [];
            xneutral = [];


            % state for orientation of surfboard
            names_euler = {'alpha', 'beta', 'gamma'};
            nxc_euler = length(names_euler);
            %xmin_euler = [-10, -360, -30] /180*pi;
            %xmax_euler = [10, 0, 30] /180*pi;
            xmin_euler = [-180, -180, -180] /180*pi;
            xmax_euler = [180, 180, 180] /180*pi;
            % hard coding
            % xmin_euler = [0, 0, 0] /180*pi;
            % xmax_euler = [0, 0, 0] /180*pi;

            % state for rear calcn position of surfboard
            names_p = {'x_rearCalcn', 'y_rearCalcn', 'z_rearCalcn'}; % {'x_center', 'y_center', 'z_center'};
            nxc_p = length(names_p); % each contact point has this many state variables
            xmin_p = [-2, -1, -5];
            xmax_p = [2, 2, 5];  % [5, 0.5, 5];

            for iNxc = 1 : nxc_p
                type(iNxc) = {'p_board'};
                name(iNxc) = names_p(iNxc);
                xmin(iNxc) = xmin_p(iNxc);
                xmax(iNxc) = xmax_p(iNxc);
            end

            for iNxc = 1 : nxc_euler
                type(nxc_p + iNxc) = {'R_board'};
                name(nxc_p + iNxc) = names_euler(iNxc);
                xmin(nxc_p + iNxc) = xmin_euler(iNxc);
                xmax(nxc_p + iNxc) = xmax_euler(iNxc);
            end


            for iNxc = 1 : nxc_p
                type(nxc_p + nxc_euler+iNxc) = {'p_board_dot'}; %generalized velocities, velocitites of dofs
                name(nxc_p + nxc_euler+iNxc) = names_p(iNxc);
                xmin(nxc_p + nxc_euler+iNxc) = -30;
                xmax(nxc_p + nxc_euler+iNxc) = 30;
                xneutral(nxc_p + nxc_euler+iNxc) = 0;
            end

            for iNxc = 1 : nxc_euler
                type(2 * nxc_p + nxc_euler+iNxc) = {'R_board_dot'}; %generalized velocities, velocitites of dofs
                name(2 * nxc_p + nxc_euler+iNxc) = names_euler(iNxc);
                xmin(2 * nxc_p + nxc_euler+iNxc) = -30;
                xmax(2 * nxc_p + nxc_euler+iNxc) = 30;
                xneutral(2 * nxc_p + nxc_euler+iNxc) = 0;
            end
            xneutral(1:nxc_euler) = 0;

            % hard coding
            % if strcmp(obj.surfboard.curRearFoot, 'left')
            %     xmin_p = [-0.125, 0.0, -0.6]; % for rear foot = left
            %     xmax_p = [-0.125, 0.0, -0.6];
            % elseif strcmp(obj.surfboard.curRearFoot, 'right')
            %     xmin_p = [-0.125, 0.0, 0.6]; % for rear foot = right
            %     xmax_p = [-0.125, 0.0, 0.6];
            % end

            %             xneutral(nxc_R+1 : nxc_R+nxc_p) = 0;
            if strcmp(obj.surfboard.curRearFoot, 'left')
                p_calcnRear_local = [-1, -1, -1] .* obj.surfboard.center_board_foot;   % [1, -1, 1]  [-1, -1, -1]
            elseif strcmp(obj.surfboard.curRearFoot, 'right')
                p_calcnRear_local = [-1, -1, 1] .* obj.surfboard.center_board_foot;   % [-1, -1, 1]
            end
            p_calcnRear_local(2) = 0; % board is assumend to be 2D

            % xneutral(2*nxc_euler+1) = p_calcnRear_local(1);
            % xneutral(2*nxc_euler+2) = p_calcnRear_local(2);
            % xneutral(2*nxc_euler+3) = p_calcnRear_local(3);


            obj.surfboard.states = table(type',name',xmin',xmax',xneutral');
            obj.surfboard.states.Properties.VariableNames = {'type','name','xmin','xmax','xneutral'};
            obj.surfboard.nStates = height(obj.surfboard.states);

            % merge states from "normal" model with states from surfboard
            obj.states_all = [obj.states; obj.surfboard.states];
            obj.nStates_all = height(obj.states_all);

        end


        %======================================================================
        %> @brief Function defining the table Gait3d.states
        %>
        %> @details
        %> Table lists type, name, xmin, xmax and xneutral
        %>
        %> @todo
        %> Variables of contact points of neutral position shouldn't be zero.
        %>
        %> @param   obj     Gait3d class object
        %======================================================================
        function update_states(obj)
            type = {};
            name = {};
            xmin = [];
            xmax = [];
            xneutral = [];

            if ~isempty(obj.dofs)
                dofNames = obj.dofs.Properties.RowNames;
                type(1:obj.nDofs) = {'q'}; % generalized coordinates, dofs of the model
                name(1:obj.nDofs) = dofNames;
                xmin(1:obj.nDofs) = obj.dofs.range_osim(:,1);
                xmax(1:obj.nDofs) = obj.dofs.range_osim(:,2);
                xmin(1:3) = -pi;
                xmax(1:3) = pi;
                xneutral(1:obj.nDofs) = obj.dofs.neutral_position; % It is defined in gait3d.osim as default_value: Changing the default_value will change the passive joint moment!
                type(obj.nDofs+1:obj.nDofs*2) = {'qdot'}; %generalized velocities, velocitites of dofs
                name(obj.nDofs+1:obj.nDofs*2) = dofNames;
                xmin(obj.nDofs+1:obj.nDofs*2) = -30;
                xmax(obj.nDofs+1:obj.nDofs*2) = 30;
                xneutral(obj.nDofs+1:obj.nDofs*2) = 0;
            end

            if ~isempty(obj.muscles)
                muscleNames = obj.muscles.Properties.RowNames;
                type(obj.nDofs*2+1:obj.nDofs*2+obj.nMus) = {'s'}; % length of contractil element
                name(obj.nDofs*2+1:obj.nDofs*2+obj.nMus) = muscleNames;
                xmin(obj.nDofs*2+1:obj.nDofs*2+obj.nMus) = -1;
                xmax(obj.nDofs*2+1:obj.nDofs*2+obj.nMus) = 3;
                xneutral(obj.nDofs*2+1:obj.nDofs*2+obj.nMus) = 2; % muscle state variable s is set to 2.0 which should result in slack SEE and low muscle force
                type(obj.nDofs*2+obj.nMus+1:obj.nDofs*2+obj.nMus*2) = {'a'};
                name(obj.nDofs*2+obj.nMus+1:obj.nDofs*2+obj.nMus*2) = muscleNames;
                xmin(obj.nDofs*2+obj.nMus+1:obj.nDofs*2+obj.nMus*2) = 0;
                xmax(obj.nDofs*2+obj.nMus+1:obj.nDofs*2+obj.nMus*2) = 5;
                xneutral(obj.nDofs*2+obj.nMus+1:obj.nDofs*2+obj.nMus*2)= 0; % muscle active state a is zero
            end

            if ~isempty(obj.CPs)
                types = {'Fx', 'Fy', 'Fz', 'xc', 'yc', 'zc'}; % contact point force: Fx,Fy,Fz (in BW), contact point position: xc,yc,zc (in m)
                nxc = length(types); % each contact point has this many state variables

                contactNames = obj.CPs.Properties.RowNames;
                % change range of CPs
                cp_min = [-2 -0.5 -2 -2 -1 -5];
                cp_max = [2   4   2  2  2  5];  % [2   3   2  5  1.0  5];

                for iNxc = 1 : nxc
                    type(obj.nDofs*2+obj.nMus*2+iNxc : nxc : obj.nDofs*2+obj.nMus*2+obj.nCPs*nxc) = types(iNxc);
                    name(obj.nDofs*2+obj.nMus*2+iNxc : nxc : obj.nDofs*2+obj.nMus*2+obj.nCPs*nxc) = contactNames;
                    xmin(obj.nDofs*2+obj.nMus*2+iNxc : nxc : obj.nDofs*2+obj.nMus*2+obj.nCPs*nxc) = cp_min(:,iNxc);
                    xmax(obj.nDofs*2+obj.nMus*2+iNxc : nxc : obj.nDofs*2+obj.nMus*2+obj.nCPs*nxc) = cp_max(:,iNxc);
                end
                xneutral(obj.nDofs*2+obj.nMus*2+1 : obj.nDofs*2+obj.nMus*2+obj.nCPs*nxc) = 0;
            end


            obj.hstates = table(type',name',xmin',xmax',xneutral');
            obj.hstates.Properties.VariableNames = {'type','name','xmin','xmax','xneutral'};
            obj.hnStates= height(obj.states);

        end

        %> @brief Function to create a surf state vector
        %>
        %> @details
        %> Function to create a surf state vector which describes the
        %> surfboard's orientation and position (of the rear calc on the board
        %> Table lists type, name, xmin, xmax and xneutral

        %======================================================================
        %> @brief Function defining the table for surf constraints
        %>
        %> @details
        %> Table lists type, name, equation (string), fmin and fmax
        %>
        %>
        %> @param   obj          Gait3d class object
        %======================================================================
        function update_constraintsSurfboard(obj)
            type = {};
            name = {};
            equation = {};


            % constraints for orientation of surfboard
            names_euler = {'alpha', 'beta', 'gamma'};
            nEqu_euler = 3;
            for iEqu = 1 : nEqu_euler
                name    (iEqu) = names_euler(iEqu);
                equation(iEqu) = {'orientation of surfboard = R_calcnRear'};
            end

            % constraints for orientation of surfboard
            names_p = {'x_rearCalcn', 'y_rearCalcn', 'z_rearCalcn'};
            nEqu_p = 3;
            for iEqu = 1 : nEqu_p
                name    (nEqu_euler+iEqu) = names_p(iEqu);
                equation(nEqu_euler+iEqu) = {'fix rear foot'};
            end

            % constraints for dynamic consistency
            names_euler_dot = {'alpha_dot', 'beta_dot', 'gamma_dot'};
            nEqu_euler_dot = 3;
            for iEqu = 1 : nEqu_euler_dot
                name    (nEqu_euler+nEqu_p+iEqu) = names_euler_dot(iEqu);
                equation(nEqu_euler+nEqu_p+iEqu) = {'dR_dot - dR/dt = 0'};
            end

            % constraints for dynamic consistency
            names_p_dot = {'x_pBoard_dot', 'y_pBoard_dot', 'z_pBoard_dot'};
            nEqu_p_dot = 3;
            for iEqu = 1 : nEqu_p_dot
                name    (nEqu_euler+nEqu_p+nEqu_euler_dot+iEqu) = names_p_dot(iEqu);
                equation(nEqu_euler+nEqu_p+nEqu_euler_dot+iEqu) = {'dp_dot - dp/dt = 0'};
            end

            type(1:nEqu_euler+nEqu_p+nEqu_euler_dot+nEqu_p_dot) = {'surfboard'};


            % create table
            fmin = zeros(size(type));
            fmax = zeros(size(type));
            obj.surfboard.constraints = table(type',name',equation',fmin',fmax');
            obj.surfboard.constraints.Properties.VariableNames = {'type','name','equation','fmin','fmax'};
            obj.surfboard.nConstraints = height(obj.surfboard.constraints);

            % merge constraints from "normal" model with constraints from surfboard
            obj.constraints_all = [obj.constraints; obj.surfboard.constraints];
            obj.nConstraints_all = height(obj.constraints_all);

        end

    end

    methods (Access = public)

        %======================================================================
        %> @brief transform a point from global coordinates in surfboard coordinates
        %>
        %> @details
        %> do translation and rotation of surfboard to calculate a point from
        %> global coordinates in surfboard coordinates
        %> coordinates
        %>
        %> @param   x               Double array: State of the model (Gait3d.nStates x 1)
        %> @param   x_surf          Double array: surf states  (6 x 1)
        %> @param   p_global        Double array: point in global coordinates [3x1]
        %>
        %>
        %> @retval  p_local         Double array: point in local coordinates [3x1]
        %> @retval  R_calcnRear     Double array: Rotation matrix from
        %>                          surf to local coordinates [3x3]; depends on rotation of calcn_rear
        %> @retval  p_trans         Double array: vector of translation from local to surf coordinates [3x1]
        %> @retval  dp_local_dq     Double matrix: Derivative for Jacobian matrix p_local/dq   (3 x Gait3d.nDoFs)
        %> @retval  dp_local_dpx_global     Double matrix: Derivative for Jacobian matrix p_local/dpx_global   (1x3)
        %> @retval  dp_local_dpy_global     Double matrix: Derivative for Jacobian matrix p_local/dpy_global   (1x3)
        %> @retval  dp_local_dpz_global     Double matrix: Derivative for Jacobian matrix p_local/dpz_global   (1x3)
        %> @retval  dp_local_dR_board       Double matrix: Derivative for Jacobian matrix p_local/dR_board   (3 x 3)
        %> @retval  dp_local_dp_board       Double matrix: Derivative for Jacobian matrix p_local/dp_board   (3 x 3)
        %>
        %======================================================================
        % function [p_local, R_calcnRear, p_trans, dp_local_dq, ...
        %         dp_local_dpx_global, dp_local_dpy_global, dp_local_dpz_global, ...
        %         dp_local_dR_board, dp_local_dp_board] = getSurfCoordinates(obj, x, x_surf, p_global, dp_global_dq)
        % function [p_local, dp_local_dq, ...
        %         dp_local_dpBx, dp_local_dpBy, dp_local_dpBz, ...
        %         dp_local_dR_board, dp_local_dp_board] = getSurfCoordinates(obj, x, x_surf, p_global, dp_global_dq)
        function [p_local, dp_local_dq, ...
                dp_local_dpB, ...
                dp_local_dRB] = getSurfCoordinates(obj, x, x_surf, p_global, dp_global_dq)

            % calculate position and rotation of rear calcn
            %[p_calcnRear_global, R_calcnRear, dp_calcnRear_global_dq, dR_calcnRear_dq] = obj.getCalcnRear(x);

            % orientation of surfboard
            [~,~,~, R_boardT, dR_boardT_dq, dR_boardT_dR_board] = obj.getBoardOrientation(x_surf);

            %nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
            %nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

            % center of surfboard = origin of new coordinate system
            [p_centerBoard_global, ~ , ~,...% dp_centerBoard_global_dq, ...
                dp_centerBoard_global_dR_board, dp_centerBoard_global_dp_board] = obj.getCenterSurfboard(x, x_surf);


            if nargin > 3
                % translation to surfboard coordinates
                % dp_local(q) p_centerBoard_global(p,R)
                p_trans = p_global - p_centerBoard_global;

                % rotation in surfboard coordinates
                %!!!
                p_local = R_boardT * p_trans;

                if nargin > 4
                    % calculate derivative of p_local with respect to each q
                    dp_trans_dq = dp_global_dq;% - dp_centerBoard_global_dq;  % p_global is independent from q

                    % dp_local_dq(1,:) = dR_boardT_dq(1,:) .* p_trans(1) + R_boardT(1,1) * dp_trans_dq(1,:) + dR_boardT_dq(2,:) .* p_trans(2) + R_boardT(1,2) * dp_trans_dq(2,:) + dR_boardT_dq(3,:) .* p_trans(3) + R_boardT(1,3) * dp_trans_dq(3,:);
                    % dp_local_dq(2,:) = dR_boardT_dq(4,:) .* p_trans(1) + R_boardT(2,1) * dp_trans_dq(1,:) + dR_boardT_dq(5,:) .* p_trans(2) + R_boardT(2,2) * dp_trans_dq(2,:) + dR_boardT_dq(6,:) .* p_trans(3) + R_boardT(2,3) * dp_trans_dq(3,:);
                    % dp_local_dq(3,:) = dR_boardT_dq(7,:) .* p_trans(1) + R_boardT(3,1) * dp_trans_dq(1,:) + dR_boardT_dq(8,:) .* p_trans(2) + R_boardT(3,2) * dp_trans_dq(2,:) + dR_boardT_dq(9,:) .* p_trans(3) + R_boardT(3,3) * dp_trans_dq(3,:);
                    % dp_local_dq(1,:) = R_boardT(1,1) * dp_trans_dq(1,:) + R_boardT(1,2) * dp_trans_dq(2,:) + R_boardT(1,3) * dp_trans_dq(3,:);
                    % dp_local_dq(2,:) = R_boardT(2,1) * dp_trans_dq(1,:) + R_boardT(2,2) * dp_trans_dq(2,:) + R_boardT(2,3) * dp_trans_dq(3,:);
                    % dp_local_dq(3,:) = R_boardT(3,1) * dp_trans_dq(1,:) + R_boardT(3,2) * dp_trans_dq(2,:) + R_boardT(3,3) * dp_trans_dq(3,:);

                    % %TOREMOVE
                    % % derivative of p_local with respect to each p_global
                    % dp_centerBoard_global_dp_global = 0;
                    %
                    % %dxc/dpx
                    % dp_local_dpBx(1) = R_boardT(1,1) * ( 0 - dp_centerBoard_global_dp_global);
                    % %dyc/dpx
                    % dp_local_dpBx(2) = R_boardT(2,1) * ( 0 - dp_centerBoard_global_dp_global);
                    % %dzc/dpx
                    % dp_local_dpBx(3) = R_boardT(3,1) * ( 0 - dp_centerBoard_global_dp_global);
                    %
                    % dp_local_dpBy(1) = R_boardT(1,2) * ( 0 - dp_centerBoard_global_dp_global);
                    % dp_local_dpBy(2) = R_boardT(2,2) * ( 0 - dp_centerBoard_global_dp_global);
                    % dp_local_dpBy(3) = R_boardT(3,2) * ( 0 - dp_centerBoard_global_dp_global);
                    %
                    % dp_local_dpBz(1) = R_boardT(1,3) * ( 0 - dp_centerBoard_global_dp_global);
                    % dp_local_dpBz(2) = R_boardT(2,3) * ( 0 - dp_centerBoard_global_dp_global);
                    % dp_local_dpBz(3) = R_boardT(3,3) * ( 0 - dp_centerBoard_global_dp_global);


                    dp_local_dq = R_boardT * dp_trans_dq;

                    dp_trans_dpB = - dp_centerBoard_global_dp_board;
                    dp_local_dpB = R_boardT * dp_trans_dpB;

                    dp_local_dalpha = reshape(dR_boardT_dR_board(:,1), 3, 3);
                    dp_local_dbeta = reshape(dR_boardT_dR_board(:,2), 3, 3);
                    dp_local_dgamma = reshape(dR_boardT_dR_board(:,3), 3, 3);

                    %  dp_local_dRB(1,:) = dp_local_dalpha * p_trans;
                    %  dp_local_dRB(2,:) = dp_local_dbeta * p_trans;
                    %  dp_local_dRB(3,:) = dp_local_dgamma * p_trans;

                    %dp_local_dRB = dR_boardT_dR_board * p_trans;
                    %dp_local_dRB = reshape(dp_local_dRB, 3, 3)';

                    dp_trans_dR_board = - dp_centerBoard_global_dR_board;

                    dp_local_dRB(1,:) = dR_boardT_dR_board(1,:) .* p_trans(1) + R_boardT(1,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(4,:) .* p_trans(2) + R_boardT(1,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(7,:) .* p_trans(3) + R_boardT(1,3) * dp_trans_dR_board(3,:);
                    dp_local_dRB(2,:) = dR_boardT_dR_board(2,:) .* p_trans(1) + R_boardT(2,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(5,:) .* p_trans(2) + R_boardT(2,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(8,:) .* p_trans(3) + R_boardT(2,3) * dp_trans_dR_board(3,:);
                    dp_local_dRB(3,:) = dR_boardT_dR_board(3,:) .* p_trans(1) + R_boardT(3,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(6,:) .* p_trans(2) + R_boardT(3,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(9,:) .* p_trans(3) + R_boardT(3,3) * dp_trans_dR_board(3,:);

                end

                % derivatives with respect to R_board
                % dp_trans_dR_board = - dp_centerBoard_global_dR_board;
                %
                % dp_local_dR_board(1,:) = dR_boardT_dR_board(1,:) .* p_trans(1) + R_boardT(1,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(4,:) .* p_trans(2) + R_boardT(1,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(7,:) .* p_trans(3) + R_boardT(1,3) * dp_trans_dR_board(3,:);
                % dp_local_dR_board(2,:) = dR_boardT_dR_board(2,:) .* p_trans(1) + R_boardT(2,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(5,:) .* p_trans(2) + R_boardT(2,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(8,:) .* p_trans(3) + R_boardT(2,3) * dp_trans_dR_board(3,:);
                % dp_local_dR_board(3,:) = dR_boardT_dR_board(3,:) .* p_trans(1) + R_boardT(3,1) * dp_trans_dR_board(1,:) + dR_boardT_dR_board(6,:) .* p_trans(2) + R_boardT(3,2) * dp_trans_dR_board(2,:) + dR_boardT_dR_board(9,:) .* p_trans(3) + R_boardT(3,3) * dp_trans_dR_board(3,:);
                %
                % % derivatives with respect to p_board
                % dp_trans_dp_board = - dp_centerBoard_global_dp_board; %zeros(size(dp_centerBoard_global_dp_board));%
                %
                % dp_local_dp_board(1,:) = R_boardT(1,1) * dp_trans_dp_board(1,:) + R_boardT(1,2) * dp_trans_dp_board(2,:) + R_boardT(1,3) * dp_trans_dp_board(3,:);
                % dp_local_dp_board(2,:) = R_boardT(2,1) * dp_trans_dp_board(1,:) + R_boardT(2,2) * dp_trans_dp_board(2,:) + R_boardT(2,3) * dp_trans_dp_board(3,:);
                % dp_local_dp_board(3,:) = R_boardT(3,1) * dp_trans_dp_board(1,:) + R_boardT(3,2) * dp_trans_dp_board(2,:) + R_boardT(3,3) * dp_trans_dp_board(3,:);
            end
        end


        function[fx_global_pos, fy_global_pos, fz_global_pos, dfx_global_pos_dq, dfy_global_pos_dq, dfz_global_pos_dq] = getCPsfromAnkle(obj,x, iCP)
            % Fix CPs
            if iCP < 9
                no_calcn = find(strcmp(obj.segments.Properties.RowNames, 'calcn_r'));
                if iCP > 4
                    no_calcn = find(strcmp(obj.segments.Properties.RowNames, 'toes_r'));
                end
            else
                no_calcn = find(strcmp(obj.segments.Properties.RowNames, 'calcn_l'));
                if iCP > 12
                    no_calcn = find(strcmp(obj.segments.Properties.RowNames, 'toes_l'));
                end
            end

            % position of calcn of rear foot
            [FK, dFKdq]= obj.getFkin(x(1:obj.nDofs));
            p_calcn_global(:) = FK((no_calcn-2)*12 + (1:3));
            R_calcn = reshape(FK((no_calcn-2)*12 +(4:12)), 3, 3)';

            dp_calcn_global_dq = dFKdq((no_calcn-2)*12 +(1:3),:); % 3 x 33
            dR_calcn_dq = dFKdq((no_calcn-2)*12 +(4:12),:); % 9 x 33

            glob_CP_pos = R_calcn * obj.CPs.position(iCP,:)'; % 1 x 3

            for iDof = 1:obj.nDofs
                dR_calcn_dq_3x3 = reshape(dR_calcn_dq(:,iDof), 3, 3)';
                dglob_CP_pos(:,iDof) = dR_calcn_dq_3x3 * obj.CPs.position(iCP,:)'; % 9 x 33
            end

            fy_global_pos = p_calcn_global(2) + glob_CP_pos(2); % 1 x 1
            fx_global_pos = p_calcn_global(1) + glob_CP_pos(1);
            fz_global_pos = p_calcn_global(3) + glob_CP_pos(3);

            dfy_global_pos_dq(:) = dp_calcn_global_dq(2,:) + dglob_CP_pos(2,:); % 1 x 33
            dfx_global_pos_dq(:) = dp_calcn_global_dq(1,:) + dglob_CP_pos(1,:); % 1 x 33
            dfz_global_pos_dq(:) = dp_calcn_global_dq(3,:) + dglob_CP_pos(3,:); % 1 x 33

        end



        %======================================================================
        %> @brief calculate orientation of surfboard using Euler angles
        %>
        %> @param    x_surf                  Double array: Surf state of the model (6 x 1)
        %>
        %> @retval   R_board_3x3             Double matrix: orientation of surfboard [3x3]
        %> @retval   dR_board_dq             Double matrix: Derivative for Jacobian matrix R_board_3x3/dq [9 x Gait3d.nDofs]
        %> @retval   dR_board_dR_board       Double matrix: Derivative for Jacobian matrix R_board_3x3/dR_board [9 x 3]
        %> @retval   R_boardT                Double matrix: transpose of orientation of surfboard [3x3]
        %> @retval   dR_boardT_dq            Double matrix: Derivative for Jacobian matrix R_boardT/dq [9 x Gait3d.nDofs]
        %> @retval   dR_boardT_dR_board      Double matrix: Derivative for Jacobian matrix R_boardT/dR_board [9 x 3]
        %>
        %>
        %======================================================================
        function [R_board_3x3, dR_board_dq, dR_board_dR_board, R_boardT, dR_boardT_dq, dR_boardT_dR_board, d2R_board_dR_board] = getBoardOrientation(obj, x_surf)

            % with 3 states for R_board: euler angles to calculate rotation matrix
            alpha = x_surf(find(strcmp('alpha', obj.surfboard.states.name) & strcmp('R_board', obj.surfboard.states.type)));
            beta  = x_surf(find(strcmp('beta', obj.surfboard.states.name) & strcmp('R_board', obj.surfboard.states.type)));
            gamma = x_surf(find(strcmp('gamma', obj.surfboard.states.name) & strcmp('R_board', obj.surfboard.states.type)));

            % Basis-Rotationsmatrizen
            Rz = [cos(alpha), -sin(alpha), 0; sin(alpha), cos(alpha), 0; 0, 0, 1];
            Ry = [cos(beta), 0, sin(beta); 0, 1, 0; -sin(beta), 0, cos(beta)];
            Rx = [1, 0, 0; 0, cos(gamma), -sin(gamma); 0, sin(gamma), cos(gamma)];

            % Erste Ableitungen der Basis-Matrizen
            dRz = [-sin(alpha), -cos(alpha), 0; cos(alpha), -sin(alpha), 0; 0, 0, 0];
            dRy = [-sin(beta), 0, cos(beta); 0, 0, 0; -cos(beta), 0, -sin(beta)];
            dRx = [0, 0, 0; 0, -sin(gamma), -cos(gamma); 0, cos(gamma), -sin(gamma)];

            % Zweite Ableitungen der Basis-Matrizen (rein)
            d2Rz = [-cos(alpha), sin(alpha), 0; -sin(alpha), -cos(alpha), 0; 0, 0, 0];
            d2Ry = [-cos(beta), 0, -sin(beta); 0, 0, 0; sin(beta), 0, -cos(beta)];
            d2Rx = [0, 0, 0; 0, -cos(gamma), sin(gamma); 0, -sin(gamma), -cos(gamma)];

            % --- 1. Position (Rotation Matrix) ---
            R_board_3x3 = Rz * Ry * Rx;
            R_boardT = R_board_3x3';

            % --- 2. Erste Ableitungen (Jacobian) ---
            dR_da = dRz * Ry * Rx;
            dR_db = Rz * dRy * Rx;
            dR_dg = Rz * Ry * dRx;

            dR_board_dR_board = [reshape(dR_da, 9, 1), reshape(dR_db, 9, 1), reshape(dR_dg, 9, 1)];

            % --- 3. Zweite Ableitungen (Hessian Tensor 9x3x3) ---
            % d2R_board_dR_board(:, i, j) entspricht d2R / (dq_i * dq_j)
            d2R = zeros(9, 3, 3);

            % Reine zweite Ableitungen (Diagonale des Hessians)
            d2R(:,1,1) = reshape(d2Rz * Ry * Rx, 9, 1); % d2R/da2
            d2R(:,2,2) = reshape(Rz * d2Ry * Rx, 9, 1); % d2R/db2
            d2R(:,3,3) = reshape(Rz * Ry * d2Rx, 9, 1); % d2R/dg2

            % Gemischte zweite Ableitungen (Symmetrie nutzen: d2R/dadb == d2R/dbda)
            d2R_dadb = reshape(dRz * dRy * Rx, 9, 1);
            d2R(:,1,2) = d2R_dadb; d2R(:,2,1) = d2R_dadb;

            d2R_dadg = reshape(dRz * Ry * dRx, 9, 1);
            d2R(:,1,3) = d2R_dadg; d2R(:,3,1) = d2R_dadg;

            d2R_dbdg = reshape(Rz * dRy * dRx, 9, 1);
            d2R(:,2,3) = d2R_dbdg; d2R(:,3,2) = d2R_dbdg;

            d2R_board_dR_board = d2R;

            % --- Hilfsausgänge (wie in deinem Original) ---
            dR_board_dq = zeros(9, obj.nDofs); % Müsste mit den korrekten Indizes befüllt werden
            dR_boardT_dq = zeros(9, obj.nDofs);

            % Transponierte Ableitung (einfach aus dR_board_dR_board umordnen)
            % Index-Map für Transposition einer 3x3 Matrix in 9x1 Vektor:
            % [1 4 7; 2 5 8; 3 6 9] -> transponiert -> [1 2 3; 4 5 6; 7 8 9]
            T_idx = [1, 4, 7, 2, 5, 8, 3, 6, 9];
            dR_boardT_dR_board = dR_board_dR_board(T_idx, :);
            
            % R_board_3x3 = eul2rotm([alpha, beta, gamma], 'ZYX');
            %
            % R_boardT = R_board_3x3';
            %
            % dR_board_dq = zeros(9, obj.nDofs);
            % dR_boardT_dq = zeros(9, obj.nDofs);
            %
            % Rz = [cos(alpha), -sin(alpha), 0;...
            %       sin(alpha),  cos(alpha), 0;...
            %       0         ,  0         , 1];
            % Ry = [cos(beta), 0,  sin(beta);...
            %       0        , 1,  0        ;...
            %       -sin(beta), 0, cos(beta)];
            % Rx = [1,  0        ,  0         ;...
            %       0, cos(gamma), -sin(gamma);...
            %       0, sin(gamma),  cos(gamma)];
            %
            % dRz_dalpha = [-sin(alpha), -cos(alpha), 0;...
            %                cos(alpha), -sin(alpha), 0;...
            %                0         ,  0         , 0];
            % dRy_dbeta = [-sin(beta), 0,  cos(beta);...
            %               0        , 0,  0        ;...
            %              -cos(beta), 0, -sin(beta)];
            % dRx_dgamma = [0,  0         ,  0         ;...
            %               0, -sin(gamma), -cos(gamma);...
            %               0,  cos(gamma), -sin(gamma)];
            %
            % d2Rz_dalpha = [-cos(alpha), sin(alpha), 0;...
            %                -sin(alpha), -cos(alpha), 0;...
            %                0         ,  0         , 0];
            % d2Ry_dbeta = [-cos(beta), 0,  -sin(beta);...
            %               0        , 0,  0        ;...
            %              sin(beta), 0, -cos(beta)];
            % d2Rx_dgamma = [0,  0         ,  0         ;...
            %               0, -cos(gamma), sin(gamma);...
            %               0,  -sin(gamma), -cos(gamma)];
            %
            % dR_board_3x3_dalpha = dRz_dalpha * Ry * Rx;
            % dR_board_3x3_dbeta = Rz * dRy_dbeta * Rx;
            % dR_board_3x3_dgamma = Rz * Ry * dRx_dgamma;
            %
            % d2R_dalpha_dbeta  = dRz_dalpha * dRy_dbeta * Rx;
            % d2R_dalpha_dgamma = dRz_dalpha * Ry * dRx_dgamma;
            % d2R_dbeta_dgamma  = Rz * dRy_dbeta * dRx_dgamma;
            %
            % d2R_board_3x3_dalpha = d2Rz_dalpha * Ry * Rx;
            % d2R_board_3x3_dbeta = Rz * d2Ry_dbeta * Rx;
            % d2R_board_3x3_dgamma = Rz * Ry * d2Rx_dgamma;
            %
            % % Berechnung der zeitlichen Ableitung jeder Spalte der Jacobi (dot_J)
            % % Spalte 1 (Ableitung nach alpha)
            % dot_J1 = d2R_dalpha_dalpha * da + d2R_dalpha_dbeta * db + d2R_dalpha_dgamma * dg;
            % % Spalte 2 (Ableitung nach beta)
            % dot_J2 = d2R_dalpha_dbeta * da  + d2R_dbeta_dbeta * db + d2R_dbeta_dgamma * dg;
            % % Spalte 3 (Ableitung nach gamma)
            % dot_J3 = d2R_dalpha_dgamma * da + d2R_dbeta_dgamma * db + d2R_dgamma_dgamma * dg;
            %
            % d2R_board_dR_board(:,1) = reshape(d2R_board_3x3_dalpha,9,1);
            % d2R_board_dR_board(:,2) = reshape(d2R_board_3x3_dbeta,9,1);
            % d2R_board_dR_board(:,3) = reshape(d2R_board_3x3_dgamma,9,1);
            %
            %
            % % dR_board_dR_board = zeros(9,3);
            % dR_board_dR_board(:,1) = reshape(dR_board_3x3_dalpha,9,1);
            % dR_board_dR_board(:,2) = reshape(dR_board_3x3_dbeta,9,1);
            % dR_board_dR_board(:,3) = reshape(dR_board_3x3_dgamma,9,1);
            %
            % dR_boardT_dR_board = [dR_board_dR_board(1,:); dR_board_dR_board(4,:); dR_board_dR_board(7,:); ...
            %                       dR_board_dR_board(2,:); dR_board_dR_board(5,:); dR_board_dR_board(8,:); ...
            %                       dR_board_dR_board(3,:); dR_board_dR_board(6,:); dR_board_dR_board(9,:)];

        end


        %======================================================================
        %> @brief calculate position and orientation of rear foot on surfboard
        %>
        %> @details
        %> calculation of position and orientation of rear calcn on
        %> surfboard using forward kinematics
        %>
        %> @param    x                       Double array: State of the model (Gait3d.nStates x 1)
        %>
        %> @retval   p_calcnRear_global      Double array: global coordinates of position of calcn at rear foot [1x3]
        %> @retval   R_calcnRear             Double matrix: global coordinates of orientation of calcn at rear foot [3x3]
        %>                                   (R_calcnRear: rotation from global coordinates system in surf coordinates)
        %>                                   (R_calcnRear': rotation from surf coordinates system in global coordinates)
        %> @retval   dp_calcnRear_global_dq  Double matrix: Derivative for Jacobian matrix p_calcnRear_global/dq [3 x Gait3d.nDofs]
        %> @retval   dR_calcnRear_dq         Double matrix: Derivative for Jacobian matrix R_calcnRear/dq [9 x Gait3d.nDofs]
        %>
        %>
        %======================================================================
        function [p_calcnRear_global, R_calcnRear, dp_calcnRear_global_dq, dR_calcnRear_dq] = getCalcnRear(obj, x)

            % index of calcn of rear foot
            if strcmp(obj.surfboard.curRearFoot, 'left')
                no_calcnRear = find(strcmp(obj.segments.Properties.RowNames, 'calcn_l'));
            elseif strcmp(obj.surfboard.curRearFoot, 'right')
                no_calcnRear = find(strcmp(obj.segments.Properties.RowNames, 'calcn_r'));
            end

            % position of calcn of rear foot
            [FK, dFKdq]= obj.getFkin(x(1:obj.nDofs));
            p_calcnRear_global(:) = FK((no_calcnRear-2)*12 + (1:3));
            dp_calcnRear_global_dq(:,:) = dFKdq((no_calcnRear-2)*12 +(1:3),:);

            % orientation of calcn of rear foot
            R_calcnRear = reshape(FK((no_calcnRear-2)*12 +(4:12)), 3, 3)';
            dR_calcnRear_dq = dFKdq((no_calcnRear-2)*12 +(4:12),:);

        end

        %======================================================================
        %> @brief calculate position of surfboard's center
        %>
        %> @param    x                          Double array: State of the model (Gait3d.nStates x 1)
        %> @param    x_surf                     Double array: Surf State of the model (6 x 1)
        %>
        %> @retval   p_centerBoard_global       Double array: global coordinates of position of center of surfboard [1x3]
        %> @retval   p_calcnRear_local          Double array: local coordinates of position of rear calcaneus [1x3]
        %> @retval   dp_centerBoard_global_dq   Double matrix: Derivative for Jacobian matrix p_centerBoard_global/dq [3 x Gait3d.nDofs]
        %> @retval   dp_centerBoard_global_dR_board     Double matrix: Derivative for Jacobian matrix p_centerBoard_global/dR_board [3 x 3]
        %> @retval   dp_centerBoard_global_dp_board     Double matrix: Derivative for Jacobian matrix p_centerBoard_global/dp_board [3 x 3]
        %>
        %======================================================================
        function [p_centerBoard_global, p_calcnRear_local, dp_centerBoard_global_dq, dp_centerBoard_global_dR_board, dp_centerBoard_global_dp_board] = getCenterSurfboard(obj, x, x_surf)

            % calculate position and rotation from rear calcn
            [p_calcnRear_global, R_calcnRear, dp_calcnRear_global_dq, dR_calcnRear_dq] = obj.getCalcnRear(x);

            % nStates_R_board = size(find(strcmp(obj.surfboard.states.type, 'R_board')),1);
            % nStates_p_board = size(find(strcmp(obj.surfboard.states.type, 'p_board')),1);

            % orientation of surfboard
            [R_board, dR_board_dq, dR_board_dR_board, R_boardT, dR_boardT_dq, dR_boardT_dR_board] = obj.getBoardOrientation(x_surf);

            % position of rear calcn on surfboard
            p_board_calc_global = x_surf(strcmp('p_board', obj.surfboard.states.type));
            dp_board_dq = zeros(3, obj.nDofs);
            dp_board_dp_board = eye(3);

            if strcmp(obj.surfboard.curRearFoot, 'left')
                p_calcnRear_local = [-1, -1, -1] .* obj.surfboard.center_board_foot;   % [1, -1, 1]  [-1, -1, -1]
            elseif strcmp(obj.surfboard.curRearFoot, 'right')
                p_calcnRear_local = [-1, -1, 1] .* obj.surfboard.center_board_foot;   % [-1, -1, 1]
            end
            p_calcnRear_local(2) = 0; % surfboard is assumed to be 2D

            % center of surfboard = origin of new coordinate system
            p_centerBoard_global = p_board_calc_global - R_board * p_calcnRear_local';

            % derivatives with respect to q
            dp_centerBoard_global_dq(1,:) = dp_board_dq(1,:) - ( dR_board_dq(1,:) .* p_calcnRear_local(1) + dR_board_dq(2,:) .* p_calcnRear_local(2) + dR_board_dq(3,:) .* p_calcnRear_local(3) );
            dp_centerBoard_global_dq(2,:) = dp_board_dq(2,:) - ( dR_board_dq(4,:) .* p_calcnRear_local(1) + dR_board_dq(5,:) .* p_calcnRear_local(2) + dR_board_dq(6,:) .* p_calcnRear_local(3) );
            dp_centerBoard_global_dq(3,:) = dp_board_dq(3,:) - ( dR_board_dq(7,:) .* p_calcnRear_local(1) + dR_board_dq(8,:) .* p_calcnRear_local(2) + dR_board_dq(9,:) .* p_calcnRear_local(3) );

            % derivatives with respect to R_board
            dp_centerBoard_global_dR_board(1,:) = - (dR_board_dR_board(1,:) .* p_calcnRear_local(1) + dR_board_dR_board(4,:) .* p_calcnRear_local(2) + dR_board_dR_board(7,:) .* p_calcnRear_local(3) );
            %% 
            %% 
            dp_centerBoard_global_dR_board(2,:) = - (dR_board_dR_board(2,:) .* p_calcnRear_local(1) + dR_board_dR_board(5,:) .* p_calcnRear_local(2) + dR_board_dR_board(8,:) .* p_calcnRear_local(3) );
            dp_centerBoard_global_dR_board(3,:) = - (dR_board_dR_board(3,:) .* p_calcnRear_local(1) + dR_board_dR_board(6,:) .* p_calcnRear_local(2) + dR_board_dR_board(9,:) .* p_calcnRear_local(3) );

            % derivatives with respect to p_board
            dp_centerBoard_global_dp_board(1,:) = dp_board_dp_board(1,:);
            dp_centerBoard_global_dp_board(2,:) = dp_board_dp_board(2,:);
            dp_centerBoard_global_dp_board(3,:) = dp_board_dp_board(3,:);

        end



        %> @cond DO_NOT_DOCUMENT
        %======================================================================
        %> @brief Helper function to apply the slopes to the coordinates
        %>
        %> @param   obj    Gait3d class object
        %> @param   x      Double (vector/matrix): x coordinate before applying the slope
        %> @param   y      Double (vector/matrix): y coordinate before applying the slope
        %> @param   z      Double (vector/matrix): z coordinate before applying the slope
        %> @param   angle  Double: angle for slope in degree
        %>
        %> @retval  xRot   Double (vector/matrix): x coordinate after applying the slope
        %> @retval  yRot   Double (vector/matrix): y coordinate after applying the slope
        %> @retval  zRot   Double (vector/matrix): z coordinate after applying the slope

        %======================================================================
        function [xRot, yRot, zRot] = applySlope(obj, x, y, z, angle)
            if nargin == 4
                angle = obj.surfboard.slope;   % 20°
                % hard coding
                % angle = 10;
                % angle = 0;

                if isempty(obj.surfboard.slope)
                    xRot = x;
                    yRot = y;
                    zRot = z;
                end
            end
            xRot = cosd(angle)*x - sind(angle)*y;
            yRot = sind(angle)*x + cosd(angle)*y;
            zRot = z;
        end


        %> ======================================================================
        %> @brief Function to calculate the center of pressure
        %>
        %> @details
        %> It solves the center of pressure (COP) coordinates from: COP x F + Ty = M, where COP
        %> is a point in the XZ plane and Ty is the "free moment" on the Y axis.
        %> expand the equation:
        %>   1. COPy * Fz - COPz * Fy + 0  = Mx
        %>   2. COPz * Fx - COPx * Fz + Ty = My
        %>   3. COPx * Fy - COPy * Fx + 0  = Mz
        %>
        %> Use COPy = 0, to get COPx = Mz / Fy  and COPz = -Mx / Fy
        %>
        %> For 2D, COPz will be 0.
        %>
        %> @param   obj      Model class object
        %> @param   grf      Double vector: Ground contact vector containing Fx, Fy, Fz, Mx, My, Mz (right), and
        %>                   Fx, Fy, Fz, Mx, My, Mz (left) (12)
        %> @retval  CoP_r    Double vector: Center of pressure in x, y and z direction for right foot (3)
        %> @retval  CoP_l    Double vector: Center of pressure in x, y and z direction for left foot (3)
        %======================================================================
        % function [CoP_r, CoP_l] = getCoP(obj, grf,  x_surf_p, R_board)
        %     % Extract forces and moments (world frame)
        %     F_r_w = grf(1:3);
        %     M_r_w = grf(4:6);
        %     F_l_w = grf(7:9);
        %     M_l_w = grf(10:12);
        % 
        %     % Transform to board frame
        %     F_r_b = R_board' * F_r_w;
        %     M_r_b = R_board' * M_r_w;
        %     F_l_b = R_board' * F_l_w;
        %     M_l_b = R_board' * M_l_w;
        % 
        %     %CoP_r_b = F_r_b.*M_r_b / (F_r_b(1)*F_r_b(3) - F_r_b(1)*F_r_b(3));
        % 
        %     % Compute CoP in board frame
        %     CoP_r_b(1) = M_r_b(3) / F_r_b(2);
        %     CoP_r_b(2) = 0;
        %     CoP_r_b(3) = -M_r_b(1) / F_r_b(2);
        % 
        %     CoP_l_b(1) = M_l_b(3) / F_l_b(2);
        %     CoP_l_b(2) = 0;
        %     CoP_l_b(3) = -M_l_b(1) / F_l_b(2);
        % 
        %     if strcmp(obj.surfboard.curRearFoot, 'left')
        %         CoP_r = x_surf_p' + R_board * CoP_r_b';
        %         CoP_l = x_surf_p' + R_board * CoP_l_b';
        %     elseif strcmp(obj.surfboard.curRearFoot, 'right')
        %         CoP_r = x_surf_p' + R_board * CoP_r_b';
        %         CoP_l = x_surf_p' + R_board * CoP_l_b';
        %     end
        % end

    end

    methods(Static, Access = protected)
        % Declared function to read Opensim file
        model = readOsim(osimfile)

        %======================================================================
        %> @brief Function used in showStick() to plot GRFs
        %>
        %> @details
        %> Plots a ground reaction force vector represented by 3D force and
        %> CoP.
        %>
        %> @param   F      Double array: Force (3 x 1)
        %> @param   CoP    Double array: Center of pressure in x, y, z coordinates (3 x 1)
        %> @param   color  String: Color (e.g. color = 'r')
        %======================================================================
        function plotgrf(F,CoP,color)

            scale = 1.0;   % scale of the force vector visualization (meters per BW)
            x = [CoP(1) CoP(1)+scale*F(1)];
            y = [CoP(2) CoP(2)+scale*F(2)];
            z = [CoP(3) CoP(3)+scale*F(3)];
            plot3(z,x,y,color,'LineWidth',2);
        end
    end
end



