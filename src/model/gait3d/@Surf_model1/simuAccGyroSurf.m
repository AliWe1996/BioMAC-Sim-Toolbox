% ======================================================================
%> @file @Gait3d/simuAccGyro.m
%> @brief Gait3d function to simulates sensors placed on 3D model
%> @details
%> Details: Gait3d::simuAccGyro()
%>
%> @author Ton,  Marlies
%> @date July, 2017
% ======================================================================

%======================================================================
%> @brief Matlab function to simulates sensors placed on 3D model
%> @public
%>
%> @details
%> Do not change "obj" or "variables" in this function!  This will allow
%> Matlab to "pass by reference" and avoid function call overhead.
%>
%> Position has to given as X, Y and Z position of sensor in segment coordinate 
%> system in m.
%>
%> Direction has to be given in axis definition, e.g [1, 0, 0].
%>
%> @param obj               Gait3d class object
%> @param variables         Table: Variable table containing the accelerometer and gyroscope data
%>                          with at least the columns: type, name, segment, position, direction
%> @param q                 Generalized coordinates (Gait3d.nDofs x 1)
%> @param qd                First derivatives of generalized coordinates (Gait3d.nDofs x 1)
%> @param qdd               Second derivatives of generalized coordinates (Gait3d.nDofs x 1)
%>                          (use NaN to skip)
%> @param idxSegment        (optional) Double array: Indices of segments fitting to respective IMU (variables.nVars.all x 1)
%>                          => It is faster to pass them than to recalculate each time.
%> @param idxAcc            (optional) Double array: Indices in variables that have type 'acc' (nAcc x 1)
%>                          => It is faster to pass them than to recalculate each time.
%> @param idxGyro           (optional) Double array: Indices in variables that have type 'gyro' (nGyro x 1)
%>                          => It is faster to pass them than to recalculate each time.
%> @param dlocalAll         (optional) Double matrix: Local direction of the IMU saved in variables (variables.nVars.all x 3)
%>                          => It is faster to pass them than to extract them each time.
%> @param plocalAll         (optional) Double matrix: Local position of the IMU saved in variables (variables.nVars.all x 3)
%>                          => It is faster to pass them than to extract them each time.
%>
%> @retval s                Simulated sensor signals (variables.nVars.all x 1)
%> @retval ds_dq            Sparse Jacobian ds/dq (variables.nVars.all x Gait3d.nDofs)
%> @retval ds_dqd           Sparse Jacobian ds/dqd (variables.nVars.all x Gait3d.nDofs)
%> @retval ds_dqdd          Sparse Jacobian ds/dqdd (variables.nVars.all x Gait3d.nDofs)
%======================================================================
function [s, ds_dpR, ds_dpRd, ds_dpRdd] = simuAccGyroSurf(obj, variables, q, qd, qdd, idxSegment, idxAcc, idxGyro, dlocalAll, plocalAll)

%% General
% Get segment indices and check if all segments sepecified in the variables table exist
if nargin < 6
    [~, idxSegment] = ismember(variables.segment, obj.surfboard.segments.Properties.RowNames);
end
if any(idxSegment==0)
    nonExistingSegments = unique(variables.segment(idxSegment==0));
    error('The following segments are not defined in the model: %s',  sprintf('%s ', nonExistingSegments{:}));
end

% Get indices of acc and gyro in variables tabale
if nargin < 7
    idxAcc = find(ismember(variables.type, 'acc'))';
end
if nargin < 8
    idxGyro = find(ismember(variables.type, 'gyro'))';
end
nAcc = numel(idxAcc); %number of accelerometer variables
nGyro = numel(idxGyro); %number of gyroscope variables
nVars = length(idxSegment); % much faster then size(variables, 1) or height(variables)

% --- Vorbereitung ---
ipBoard = find(strcmp(obj.surfboard.states.type, 'p_board'));
iRBoard = find(strcmp(obj.surfboard.states.type, 'R_board'));
qd_angles = qd(iRBoard);


if (nAcc > 0 ) || (nGyro > 0)
    % 1. Aktuellen Zustand berechnen
    [R_board, ~, dR_board_dR_board, ~, ~, ~, d2R_board_dR_board] = obj.getBoardOrientation(q); 
    
    FK(1:3) = q(ipBoard); 
    FK(4:12) = reshape(R_board, 9, 1);
    
    % Jacobi der Position (J)
    dFKdpR = zeros(12, size(q,1)); % Initialisierung sicherstellen
    dFKdpR(1:3, ipBoard) = eye(3);
    dFKdpR(4:12, iRBoard) = dR_board_dR_board;
    dFKdpRdot = zeros(size(dFKdpR));
    dFKdpRdotdot = zeros(size(dFKdpR));
    
    % 2. Zeitliche Ableitung der Jacobi (dot_J) analytisch berechnen
    dot_J_R = zeros(9, 3);
    for i = 1:3
        dot_J_R = dot_J_R + d2R_board_dR_board(:,:,i) * qd_angles(i);
    end
    dFKdotdpR = zeros(12, size(q,1));
    dFKdotdpR(4:12, iRBoard) = dot_J_R;
    
    % Geschwindigkeit im Arbeitsraum
    FKdot = dFKdpR * qd;

    % 3. Ableitungen der Geschwindigkeit (Jacobians von FKdot)
    dFKdotdpRdot = dFKdpR; % d(J*qd)/dqd = J (am aktuellen q!)
    
    % dFKdotdpR (das ist d(J*qd)/dq). 
    % Hier nutzen wir die Hesse-Matrix: d(J*qd)/dq_i = (dJ/dq_i) * qd
    dFKdotdpR_analytical = zeros(12, size(q,1));
    for i = 1:3
        % Die i-te Spalte der Ortsableitung von FKdot
        dFKdotdpR_analytical(4:12, iRBoard(i)) = d2R_board_dR_board(:,:,i) * qd_angles;
    end
    dFKdotdpR = dFKdotdpR_analytical; 
end

if (nAcc > 0)
    qdd_angles = qdd(iRBoard);
    % --- Beschleunigungsebene ---
    FKdotdot = dFKdotdpR * qd + dFKdpR * qdd;
    
    % 1. dFKdotdot / dqdd = J
    dFKdotdotdpRdotdot = dFKdpR;
    dFKdotdpRdotdot = zeros(size(dFKdotdotdpRdotdot));
    
    % 2. dFKdotdot / dqd = 2 * dot_J
    dFKdotdotdpRdot = 2 * dFKdotdpR ;%- (1/h) * dFKdpR(4:12,iRBoard);
    
    % 3. dFKdotdot / dq (Der komplexe Teil)
    % Wir leiten (J*qdd + dot_J*qd) nach q ab.
    
    % Term A: d(J*qdd)/dq
    termA = zeros(9, 3);
    for i = 1:3
        termA(:, i) = d2R_board_dR_board(:,:,i) * qdd_angles;
    end
    
    % Term B: d(dot_J*qd)/dq -> Numerisch über Schleife für jeden Winkel
    termB = zeros(9, 3);
    h = 1e-7;
    for i = 1:3
        q_h = q;
        q_h(iRBoard(i)) = q_h(iRBoard(i)) + h;
        
        % Hole Hesse am verschobenen Punkt
        [~, ~, ~, ~, ~, ~, d2R_h] = obj.getBoardOrientation(q_h);
        
        % Berechne dot_J am verschobenen Punkt
        dot_J_h = zeros(9, 3);
        for j = 1:3
            dot_J_h = dot_J_h + d2R_h(:,:,j) * qd_angles(j);
        end
        
        % Differenz des Produkts (dot_J * qd)
        val_current = dot_J_R * qd_angles;
        val_h       = dot_J_h * qd_angles;
        
        termB(:, i) = (val_h - val_current) / h;
    end
    
    dFKdotdotdpR = zeros(12, size(q,1));
    dFKdotdotdpR(4:12, iRBoard) = termA + termB;

    if nargin < 10
        plocalAll = variables.position(1,:)'; % get it for later
    end
end

% Initialize the outputs
s = zeros(nVars, 1);
if (nargout > 1)
    ds_dpR = zeros(nVars, 6);
    ds_dpRd = zeros(nVars, 6);
    ds_dpRdd = zeros(nVars, 6);
end

%% Accelerometer
% simulate accelerometer signal
if ~isempty(idxAcc)
    g = obj.gravity';     % use transpose because Opensim stores it as a row vector
    for iVar = idxAcc
        
        % % Specific iVar
        plocal = plocalAll(iVar,:);
        if isrow(plocal); plocal = plocal'; end
        dlocal = dlocalAll(iVar,:);
        if isrow(dlocal); dlocal = dlocal'; end

        curSegment = idxSegment(iVar); %indices of tracking variables
        ip = (1:3); %(curSegment-2)*12 + (1:3);	% where the vector p is stored in FK
        iR = (4:12);% where the matrix R is stored in FK
        pdd = FKdotdot(ip);
        R = reshape(FK(1,iR), 3, 3)';     % segment orientation matrix
        % 	Rd = reshape(FKdot(iR), 3, 3)';
        Rdd = reshape(FKdotdot(iR), 3, 3)';

        % Accelerometer model: s = (R*direction) . (rdd - g),
        % where rdd is the global acceleration of the sensor and g = (0,-9.81,0)
        % Rigid body model: r   = p   + R*plocal
        %                   rdd = pdd + Rdd*plocal
        % Therefore: a = (R*direction . (pdd + Rdd*plocal - g)
        R_dlocal = (R*dlocal)'; % don't calcuate it multiple times
        s(iVar) = R_dlocal * (pdd + Rdd*plocal - g);%FKdotdot(iVar) ;%
        %R_dlocal
        % Jacobians
        if (nargout > 1)
            % derivatives with respect to q, qd, and qdd
            for iDoF = find(any(dFKdpR([ip,iR],:)))
                % ds/dq = (dR/dq*d)' * (pdd + Rdd*p - g) + (R * d)' * (dpdd/dq + dRdd/dq*p)
                ds_dpR(iVar,iDoF)   =  (reshape(dFKdpR(iR,iDoF), 3, 3)'*dlocal)' * (pdd + Rdd*plocal - g) + R_dlocal * (dFKdotdotdpR(ip,iDoF) + reshape(dFKdotdotdpR(iR,iDoF), 3, 3)'*plocal);
                % ds/dqd = (dR/dq*d)' * (dpdd/dqd * Rdd/dqd*p) using dFKdd/dqd = dFKd/dq
                ds_dpRd(iVar,iDoF)  =   R_dlocal * (2*dFKdotdpR(ip,iDoF) + reshape(2*dFKdotdpR(iR,iDoF), 3, 3)'*plocal);
                % ds/dqdd = (dR/dq*d)' * (dpdd/dqdd * Rdd/dqdd*p) using dFKdd/dqdd = dFK/dq
                ds_dpRdd(iVar,iDoF) =   R_dlocal * (dFKdpR(ip,iDoF) + reshape(dFKdpR(iR,iDoF), 3, 3)'*plocal);
            end
        end
        
    end
end
%% Gyroscope
% simulate gyroscope signal
if ~isempty(idxGyro)
    for iVar = idxGyro
        
        % Specific iVar
        dlocal = dlocalAll(iVar,:);
        if isrow(dlocal); dlocal = dlocal'; end
        
        curSegment = idxSegment(iVar); %indices of tracking variables
        iR = (4:12);	% where the matrix R is stored in FK
        R = reshape(FK(iR)', 3, 3)';
        Rd = reshape(FKdot(iR), 3, 3)';
        
        % Rate gyro model: s = direction . [W(3,2); W(1,3); W(2,1)] where W is the
        % angular velocity tensor in local coordinates: W = R' * dR/dt
        % e.g. https://shiyuzhao.wordpress.com/2011/06/08/rotation-matrix-angle-axis-angular-velocity/
        W = R' * Rd;
        s(iVar) = dlocal' * [W(3,2); W(1,3); W(2,1)];
        
        if (nargout > 1)
            % gyro signal only depends on q and qd
            for iDoF = find(any(dFKdpR(iR,:)))
                dR_dpR = reshape(dFKdpR(iR,iDoF), 3, 3)';
                dRd_dpR = reshape(dFKdotdpR(iR,iDoF), 3, 3)';
                %dRd_dpRd = reshape(dFKdotdpRdot(iR,iDoF), 3, 3)';
                dW_dpR = dR_dpR' * Rd + R' * dRd_dpR; 
                dWd_qpR = R' * dR_dpR;
                % derivatives with respect to q, qd, and qdd
                ds_dpR(iVar,iDoF)  = dlocal' * [dW_dpR(3,2); dW_dpR(1,3); dW_dpR(2,1)];
                ds_dpRd(iVar,iDoF) = dlocal' * [dWd_qpR(3,2); dWd_qpR(1,3); dWd_qpR(2,1)];
                %ds_dqdd is zero
            end
        end
        
    end
end


end
