


function obj = objective_optMetCost(x, skew, concavity, resultWalking, modelFile, trackingData, targetSpeed, targetDuration, isSymmetric, resultFileWalking, resultFileWalkingExo, problemWalking)

    % skew(1) = x(1);
    % skew(2) = x(2);
    % concavity(1) = x(3);

    concavity(1) = x(1);

    bodyweight = trackingData.subjectMass;% + randn(1, 1);% * trackingData.gravity;
    bodyheight = trackingData.subjectHeight;
    [startAngle, endAngle] = BIOROB2024.findStartEndAngles(resultWalking.problem, resultWalking.X);

    % Predefined, not zero to always have tension on cable
    minActuatedTorque = 0.5;

    % Create model with  Negative ankle curve because of different
    % definition of Exo skeleton and our odel
    model_exo = Gait2dc_HumoAnkle(startAngle, endAngle, minActuatedTorque, (0.75*bodyweight), skew, concavity, modelFile, bodyheight, bodyweight);
 
    if exist([resultFileWalkingExo '.mat'], 'file') > 0
        initialGuess = resultFileWalkingExo;
        resultWalking = load(resultFileWalkingExo);
        resultWalking = resultWalking.result;
    else
        initialGuess = resultFileWalking;
    end

    Wtrack = 1;
    problemWalkingExo = BIOROB2024.walking2D_fixedsteprate(model_exo, Wtrack, resultFileWalkingExo, trackingData, targetSpeed, targetDuration, isSymmetric, initialGuess, 1);

    %test dorsi/plantar activation state
    idxqr = find(strcmp(problemWalking.model.states.name, 'ankle_angle_r') ==1,1);
    idxql = find(strcmp(problemWalking.model.states.name, 'ankle_angle_l') ==1,1);

    q = [resultWalking.X(resultWalking.problem.idx.states(idxqr,1:resultWalking.problem.nNodes));resultWalking.X(resultWalking.problem.idx.states(idxql,1:resultWalking.problem.nNodes))];
    dq = [0; diff(q)]*resultWalking.problem.nNodes/resultWalking.X(resultWalking.problem.idx.dur);

    state = problemWalkingExo.findExoState_atan(q, dq);
    figure;
    subplot(4,1,1)
    plot(q)
    subplot(4,1,2)
    plot(dq)
    subplot(4,1,3)
    plot(state(1,:));% hold on; plot(state_orig(1,:));
    subplot(4,1,4)
    plot(state(2,:));% hold on; plot(state_orig(2,:));

    BIOROB2024.plotBezier(startAngle, endAngle, skew(1), concavity(1), skew(2), concavity(2));

    %keyboard

    % Create solver and change solver settings
    solver = IPOPT();
    solver.setOptionField('max_iter', 5000);
    % solver.setWarmstartParams(problemWalkingExo);

    % Solve the optimization problem
    resultWalkingExo = solver.solve(problemWalkingExo);
    %Save the result
    resultWalkingExo.save(resultFileWalkingExo);

    metCost = resultWalkingExo.problem.getMetabolicCost(resultWalkingExo.X);
    obj = metCost.^2;

