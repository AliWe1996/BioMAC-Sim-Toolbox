% ======================================================================
%> @file @Gait2dc_HumoAnkle/Gait2dc_HumoAnkle.m
%> @brief Gait2dc class describing the Gait2dc_HumoAnkle model
%>
%> @authors Anne Koelewijn, Alexander Weiss
%> @date 2024
% ======================================================================

% ======================================================================
%> @brief The class describes the Gait2dc_HumoAnkle model
%>
%> @details
%> - Inherits from Gait2dc
%> - Adds an exoskeleton to one of the joints (both sides), which adds
%> a supporting torque dependent on controller definition
%>
%> @todo Write a test class inheriting from Gait2dcTest
% ======================================================================
classdef Gait2dc_HumoAnkle < Gait2dc

    properties
        %>
        skew
        concavity
        P0dorsi
        P1dorsi
        P2dorsi
        P0plantar
        P1plantar
        P2plantar
        activation
        duration
        model
        trackingData
        dorsi_onset
        dorsi_offset
        plantar_offset
    end

    methods

        %======================================================================
        %> @brief Default constructor setting default Gait2dc object
        %>
        %> @details
        %> Initializes the model and the mex function.
        %>
        %> The standard model can be called using:
        %> @code
        %> Gait2dc('gait2dc_par.xls')
        %> @endcode
        %> The excelfile must be in the matlab path.
        %>
        %> @param   varargin      Variable length input with:
        %>                          - excelfile     String: Excel file with path, name and extension
        %>                          - bodyheight    (optional) Double: Bodyheight in m
        %>                          - bodymass      (optional) Double: Bodymass in kg
        %>                          - startAngle    Double: Ankle joint angle to
        %>                                              activate the respective support state
        %>                          - endAngle      Double: Ankle joint angle to
        %>                                              deactivate the respective support state
        %>                          - skew          Double array: Skew for
        %>                                              dorsi and plantar state curves
        %>                          - concavity     Double array: Concavity for
        %>                                              dorsi and plantar state curves
        %>
        %> @retval  obj           Gait2dc class object
        %======================================================================
        function [obj] = Gait2dc_HumoAnkle(startAngle, endAngle, startTorque,endTorque, skew, concavity,varargin)

            % call Gait2dc constructor
            obj = obj@Gait2dc(varargin{:});
            obj.P0dorsi = [startAngle(1), startTorque];
            obj.P0plantar = [startAngle(2), endTorque];
            obj.P2dorsi = [endAngle(1), endTorque];
            obj.P2plantar = [endAngle(2), startTorque];
            obj.concavity = concavity;
            obj.skew = skew;

            % Dorsi controlpoint
            obj.P1dorsi = obj.findSkew(skew(1), concavity(1), obj.P0dorsi, obj.P2dorsi);
            % Plantar controlpoint
            obj.P1plantar = obj.findSkew(skew(2), concavity(2), obj.P0plantar, obj.P2plantar);
        end

        %======================================================================
        %> @brief Function to compute implicit differential equation for 2D musculoskeletal model
        %>
        %> @details
        %> This function calls the mex file of gait2dc.c:
        %> [f, dfdx, dfdxdot, dfdumus, dfdMextra]  = gait2dc('Dynamics',x,xdot,umus,Mextra);
        %>
        %> with the neural excitation umus and the extra torques Mextra.
        %>
        %> The dynamic residuals will be between fmin and fmax when inputs
        %> satisfy system dynamics: fmin <= f(x,dx/dt,umus,Mextra) <= fmax
        %>
        %> The last four outputs are optional and some computation time is saved if you do
        %> not request all of them.
        %>
        %> Compared to Gait2dc.getDynamics we overwrite the dynamics of the
        %> ground contact using the equation of Nicolai Kurfess (see
        %> general description of this class Gait2dc_Shoe)
        %>
        %> @todo Don't use fixed indices. Get them from the state vector table!
        %>
        %> @param   obj         Gait2dc class object
        %> @param   x           Double array: State of the model (Gait2dc.nStates x 1)
        %> @param   xdot        Double array: State derivatives (Gait2dc.nStates x 1)
        %> @param   u           Double array: Controls of the model (Gait2dc.nControls x 1)
        %> @param   state_r     Double array: Activation fraction for dorsiflexor and plantarflexor states
        %>                       of the right leg (2 x 1)
        %> @param   dstatedq_r  Double matrix: Derivatives of right leg exoskeleton activation states w.r.t. generalized
        %>                       coordinate q of the ankle joint (2 x 1)
        %> @param   dstateddq_r Double matrix: Derivatives of right leg exoskeleton activation states w.r.t. generalized
        %>                       velocitie qdot of the ankle joint (2 x 1)
        %> @param   state_l     Double matrix: Activation fraction for dorsiflexor and plantarflexor ankle state
        %>                       of the left leg (2 x 1)
        %> @param   dstatedq_l  Doube matrix: Derivatives of left leg exoskeleton activation states w.r.t. generalized
        %>                       coordinate q of the ankle joint (2 x 1)
        %> @param   dstateddq_l Double matrix: Derivatives of left leg exoskeleton activation states w.r.t. generalized
        %>                       velocitie qdot of the ankle joint (2 x 1)
        %>
        %> @retval  f           Double array: Dynamic residuals (Gait2dc.nConstraints x 1)
        %> @retval	dfdx	    (optional) Double matrix: Transpose of Jacobian matrix df/dx 		(Gait2dc.nStates x Gait2dc.nConstraints)
        %> @retval	dfdxdot	    (optional) Double matrix: Transpose of Jacobian matrix df/dxdot 	(Gait2dc.nStates x Gait2dc.nConstraints)
        %> @retval	dfdu	    (optional) Double matrix: Transpose of Jacobian matrix df/du 		(Gait2dc.nControls x Gait3d.nConstraints)
        %======================================================================
        function [f, dfdx, dfdxdot, dfdu] = getDynamics(obj,x,xdot,u,state_r, dstatedq_r, dstateddq_r, state_l,dstatedq_l, dstateddq_l)

            % Number of global DoFs (translations)
            noGlobDof = obj.nDofs-obj.nJoints;

            idx1 = find(strcmp(obj.states.name, 'ankle_angle_r') ==1,1);
            idx2 = find(strcmp(obj.states.name, 'ankle_angle_l') ==1,1);

            % Find exoskeleton moments and add to external moment vector
            [Mankle1, dM1dq1, dM1ddq1] = obj.findExoMoment(x(idx1), state_r, dstatedq_r, dstateddq_r);
            [Mankle2, dM2dq2, dM2ddq2] = obj.findExoMoment(x(idx2), state_l, dstatedq_l, dstateddq_l);

            Mextra = [0;0;Mankle1;0;0;Mankle2]; % for joints but not for orientation and position

            % Get dynamics
            if nargout > 3
                [f, dfdx, dfdxdot, dfdu, dfdMextra] = gait2dc('Dynamics',x,xdot,u,Mextra);

                [dmdx,dmdxd] = deal(zeros(6,size(x,1)));
                dmdx(idx1-noGlobDof,idx1) = dmdx(idx1-noGlobDof,idx1)+dM1dq1;
                dmdx(idx2-noGlobDof,idx2) = dmdx(idx2-noGlobDof,idx2)+dM2dq2;
                dmdxd(idx1-noGlobDof,idx1) = dmdxd(idx1-noGlobDof,idx1)+dM1ddq1;
                dmdxd(idx2-noGlobDof,idx2) = dmdxd(idx2-noGlobDof,idx2)+dM2ddq2;

                %dfdx(1:size(dmdx,1), 1:size(dmdx,2)) = dfdx(1:size(dmdx,1), 1:size(dmdx,2)) + dmdx;% + transpose(zeros(6, size(x,1))'* dmdx);%dmdx;%transpose(dfdMextra'*dmdx);
                dfdx = dfdx + transpose(dfdMextra'*dmdx);
                dfdxdot = dfdxdot + transpose(dfdMextra'*dmdxd);
            elseif nargout > 2
                [f, dfdx, dfdxdot] = gait2dc('Dynamics',x,xdot,u,Mextra);
            elseif nargout > 1
                [f, dfdx] = gait2dc('Dynamics',x,xdot,u,Mextra);
            else
                f = gait2dc('Dynamics',x,xdot,u,Mextra);
            end

        end

        %======================================================================
        %> @brief Function to get the external moment from the exoskeleton
        %> @static
        %> @public
        %>
        %> @details
        %> We can use this static function to save coefficients we used in
        %> the past.
        %>
        %>
        %>
        %> @param   obj             Gait2dc class object
        %> @param   jointAngle      Double array: Joint angle used to compute the exoskeleton 
        %>                          moment contribution
        %> @param   state           Double rray: Activation contribution between dorsi and plantar states of the exoskeleton 
        %> @param   dstatedq        Double array: Derivatives of the exoskeleton states w.r.t. generalized 
        %>                          coordinate q of the ankle joints
        %> @param   dstateddq       Array: Derivatives of the exoskeleton states w.r.t. generalized 
        %>                          velocities qdot of the ankle joints
        %>
        %> @retval  Mexo_all        Double array: Exoskeleton moment contribution for all joints
        %> @retval  dMexodq_all     (optional) Double matrix: Derivative of exoskeleton moments 
        %>                          w.r.t. generalized coordinates q
        %> @retval  dMexoddq_all    (optional) Double matrix: Derivative of exoskeleton moments 
        %>                          w.r.t. generalized velocities qdot
        %======================================================================
        function [Mexo_all, dMexodq_all, dMexoddq_all] = findExoMoment(obj,jointAngle, state, dstatedq, dstateddq)

            % Dorsiflexion
            [Mexo_dorsi, dMexodq_dorsi] = obj.findPhaseExoMoment(jointAngle, obj.P0dorsi,  obj.P2dorsi,  obj.P1dorsi, obj.concavity(1));
            % Plantarflexion
            [Mexo_plantar, dMexodq_plantar] = obj.findPhaseExoMoment(jointAngle,  obj.P0plantar, obj.P2plantar, obj.P1plantar, obj.concavity(2));

            % Distribution of dorsi and plantar torque
            if nargout == 1
                Mexo_all = state(1) * -Mexo_dorsi + state(2) * -Mexo_plantar;
            else
                Mexo_all = state(1) * -Mexo_dorsi + state(2) * -Mexo_plantar;
                dMexodq_all = state(1) * -dMexodq_dorsi + state(2) * -dMexodq_plantar + dstatedq(1) * -Mexo_dorsi + dstatedq(2) * -Mexo_plantar;
                dMexoddq_all = dstateddq(1) * -Mexo_dorsi + dstateddq(2) * -Mexo_plantar;
            end
        end
    end

    methods(Static)

    %======================================================================
    %> @brief Function to find a control point based on skewness and concavity.
    %>
    %> @details
    %> This function determines the location of a control point between a given 
    %> start and end point. The control point is adjusted by the skew and concavity 
    %> parameters, which shape the resulting bezier curves. 
    %>
    %> @param   skew        Double: Skew parameter controlling asymmetry of
    %>                      the curves
    %> @param   concavity   Double: Concavity parameter controlling curvature of the 
    %>                      transitions
    %> @param   StartPoint  Double: Starting point of the exo skeleton torque
    %> @param   EndPoint    Double: End point of the exo skeleton torque
    %>
    %> @retval  controlPoint Double: Computed control point between StartPoint 
    %>                        and EndPoint
    %======================================================================
    function controlPoint = findSkew(skew, concavity, StartPoint, EndPoint)
        
        % Get corners of controller graph
        StartCorner = [StartPoint(1), EndPoint(2)];
        EndCorner = [EndPoint(1), StartPoint(2)];
        
        % Skew point between start and end point
        SkewPoint = StartPoint + 0.5*(1+skew)*(EndPoint-StartPoint);
        if concavity > 0
            controlPoint = (1-abs(concavity))*SkewPoint + abs(concavity)*EndCorner;
        else
            controlPoint = (1-abs(concavity))*SkewPoint + abs(concavity)*StartCorner;
        end
    end

    %======================================================================
    %> @brief Function to compute the exoskeleton moment over a movement phase.
    %>
    %> @details
    %> This function defines the exoskeleton moment for a given joint 
    %> across a specified phase, defined by start and end points that dependent on the ankle joint  angle. The moment is shaped 
    %> by a control point and a concavity parameter for a
    %> definition of the torque profile. 
    %>
    %> @param   jointAngle   Double: Current joint angle
    %> @param   startPoint   Double: Start point of the dorsi and plantar phase
    %> @param   endPoint     Double: End point of the dorsi and plantar phase
    %> @param   controlPoint Double: Control point shaping the torque
    %>                        curves
    %> @param   concavity    Double: Concavity parameter adjusting the curvature of 
    %>                        the torque profile
    %>
    %> @retval  Mexo         Double: Exoskeleton moment contribution at the given 
    %>                        joint angle 
    %> @retval  dMexodq      (optional) Double: Derivative of the exoskeleton moment 
    %>                        w.r.t. generalized coordinates q
    %======================================================================

    function [Mexo, dMexodq] = findPhaseExoMoment(jointAngle, startPoint, endPoint, controlPoint, concavity)

        dcdq = -1;

        P0 = startPoint;
        P2 = endPoint;
        P1 = controlPoint;

        if P0(1) > P2(1)

            if jointAngle > P0(1)
                u = 0;
                jointAngle1 = P0(1);
            elseif jointAngle < P2(1)
                %use linear extrapolation
                u = 1;
                jointAngle1 = P2(1);
            else
                jointAngle1 = jointAngle;
                %dudc = 0;
            end
        elseif P0(1) < P2(1)
            if jointAngle < P0(1)
                u = 0;
                jointAngle1 = P0(1);
            elseif jointAngle > P2(1)
                %use linear extrapolation
                u = 1;
                jointAngle1 = P2(1);
            else
                jointAngle1 = jointAngle;
                %dudc = 0;
            end
        else
            error('Start and End Angle cannot be equal!')
        end


        if concavity == 0
            b = P2(1) - P0(1);
            c = P0(1)-jointAngle1;

            u = -c/b;
            dudc = 1/b;
            dcdq = 1;

            Mexo = u*(P2(2)-P0(2))+P0(2);
            dMexodu = (P2(2)-P0(2));

        else
            %Step 1: find u from angle
            a = P0(1)-2*P1(1)+P2(1);
            b = 2*P1(1)-2*P0(1);
            c = P0(1)-jointAngle1;

            u1 = (-b+sqrt(b^2-4*a*c))/(2*a);
            du1dc = -1/(sqrt(b^2-4*a*c));
            u2 = (-b-sqrt(b^2-4*a*c))/(2*a);
            du2dc = 1/(sqrt(b^2-4*a*c));

            if (b^2-4*a*c) <= 0
                keyboard;
            end

            if u1 <= 1 && u1 >= 0
                u = u1;
                dudc = du1dc;
            elseif u2 <= 1 && u2 >= 0
                u = u2;
                dudc = du2dc;
            else
                %u = 0;
                if P0(1) < 0 && P2(1) < 0 && concavity > 0 && P0(1) < P2(1)
                    dudc = du1dc;
                else
                    dudc = du2dc;
                end
                %keyboard;
            end

            try

                %Step 2: find torque from u
                Mexo = u^2*(P0(2)-2*P1(2)+P2(2))+u*(2*P1(2)-2*P0(2))+P0(2);
                dMexodu = 2*u*(P0(2)-2*P1(2)+P2(2)) + 2*(P1(2)-P0(2));

            catch
                error('Check P point values');
            end
        end

        dMexodq = dMexodu*dudc*dcdq;

        if P0(1) > P2(1)
            if jointAngle > P0(1) || jointAngle < P2(1)
                %keyboard; %check if these extrapolations are correct
                Mexo = Mexo + dMexodq*(jointAngle-jointAngle1); %do linear extrapolation
            end
        elseif P0(1) < P2(1)
            if jointAngle < P0(1) || jointAngle > P2(1)
                %keyboard; %check if these extrapolations are correct
                Mexo = Mexo + dMexodq*(jointAngle-jointAngle1); %do linear extrapolation
            end
        else
            error('Start end End Angle cannot be equal!');
        end
    end
    end
end


