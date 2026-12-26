%======================================================================
%> @file runBilevel_P2.m
%> @brief Bilevel wrapper: CMA-ES outer loop, IPOPT inner loop via
%>        bilevelInnerSolve.
%>
%> @details
%> Same signature and return type as runBilevel_BO_P2.m (BO version).
%> BestSol is a struct with .Position, .Cost and .Step.
%>
%>   - Cold start seeds the CMA-ES mean from the default Bezier parameters
%>   - Each sample is tagged with its generation and sample number for
%>     logging
%>   - Warm start restores the CMA-ES mean, covariance, sigma, ps and pc
%>     from the checkpoint. The mean is resumed rather than BestSol, since
%>     the mean is what evolves alongside the covariance.
%======================================================================

function BestSol = runBilevel_P2( ...
    resultWalking, modelFile, trackingDataPath, ...
    targetSpeed, targetDuration, isSymmetric, ...
    resultFileWalking, resultFileExoBase, ...
    logFile, samplesFolder, ...
    exoMass_shank, exoMass_foot, ...
    forceColdStart)

    if nargin < 13 || isempty(forceColdStart)
        forceColdStart = false;
    end

    %% Decision variables: [skewD, skewP, concD, concP]
    nVar    = 4;
    VarMin  = [-1, -1, -1, -1];    
    VarMax  = [ 1,  1,  1,  1];   

    nominalParams = [0.0, 0.0, 0.4, 0.0];    


    % to capture the geneation history

    cmaesHistory = struct('generation', {}, 'mean', {}, 'C', {}, 'sigma', {}, ...
        'samples', {}, 'sampleCosts', {}, 'bestSoFar', {}, 'bestCostSoFar', {});
    historyFile  = fullfile(samplesFolder, 'cmaes_history.mat');


    %% CMA-ES settings
    MaxIt  = 50;   
    lambda = 4 + round(3*log(nVar));       
 
    
    mu     = round(lambda/2);         

    w      = log(mu+0.5) - log(1:mu);
    w      = w / sum(w);
    mu_eff = 1 / sum(w.^2);

    sigma0 = 0.1 * (VarMax - VarMin);    
    cs     = (mu_eff + 2) / (nVar + mu_eff + 5);
    ds     = 1 + cs + 2*max(sqrt((mu_eff-1)/(nVar+1))-1, 0);
    ENN    = sqrt(nVar) * (1 - 1/(4*nVar) + 1/(21*nVar^2));
    cc     = (4 + mu_eff/nVar) / (4 + nVar + 2*mu_eff/nVar);
    c1     = 2 / ((nVar+1.3)^2 + mu_eff);
    alpha_mu = 2;
    cmu    = min(1-c1, alpha_mu*(mu_eff-2+1/mu_eff) / ((nVar+2)^2 + alpha_mu*mu_eff/2));
    hth    = (1.4 + 2/(nVar+1)) * ENN;

    %% Cost function handle
    costFn = @(xx, tag) BIOROB2024.bilevelInnerSolve(xx, ...
        resultWalking, modelFile, trackingDataPath, ...
        targetSpeed, targetDuration, isSymmetric, ...
        resultFileWalking, resultFileExoBase, ...
        logFile, samplesFolder, ...
        exoMass_shank, exoMass_foot, tag);

    %% Initialization - warm-start if checkpoint exists and not forced cold

    checkpointFile = fullfile(fileparts(logFile), 'cmaes_checkpoint.mat');

    if exist(checkpointFile, 'file') && ~forceColdStart
        % ── Warm start ────────────────────────────────────────────────────
        ckpt = load(checkpointFile);

        % Backward-compat: old checkpoints saved only BestSol, not mean
        if isfield(ckpt, 'meanPosition')
            meanPosition = ckpt.meanPosition;
        else
            warning(['Old checkpoint format detected (no meanPosition). ', ...
                     'Falling back to BestSol.Position as mean — this is ', ...
                     'inconsistent with C/sigma. Consider forceColdStart=true.']);
            meanPosition = ckpt.BestSol.Position;
        end
        BestSol = ckpt.BestSol;
        C       = ckpt.C;
        sigma   = ckpt.sigma;
        ps      = ckpt.ps;
        pc      = ckpt.pc;

        fprintf('Warm start loaded from %s:\n', checkpointFile);
        fprintf('  Mean position: [%s]\n', num2str(meanPosition, '%.4f '));
        fprintf('  Best so far:   [%s], cost = %.4f\n', ...
                num2str(BestSol.Position, '%.4f '), BestSol.Cost);
    else
        % ── Cold start ────────────────────────────────────────────────────
        if forceColdStart && exist(checkpointFile, 'file')
            fprintf('forceColdStart=true: ignoring existing checkpoint.\n');
        end
        C       = eye(nVar);
        sigma   = sigma0;
        ps      = zeros(1, nVar);
        pc      = zeros(1, nVar);
        meanPosition = nominalParams;

        BestSol.Position = nominalParams;
        BestSol.Step     = zeros(1, nVar);
        BestSol.Cost     = Inf;

        
        fprintf('Cold start: using nominal params [%s]\n', ...
                num2str(nominalParams, '%.4f '));
    end


    %% Setup individual template 
    empty_individual.Position = [];
    empty_individual.Step     = [];
    empty_individual.Cost     = [];

    M             = repmat(empty_individual, MaxIt+1, 1);
    M(1).Position = max(VarMin, min(VarMax, meanPosition));
    M(1).Step     = zeros(1, nVar);
    M(1).Cost     = NaN;  % unevaluated

    BestCost = zeros(MaxIt, 1);

   

   
    GenMin    = zeros(MaxIt, 1);  
    GenMedian = zeros(MaxIt, 1); 
    



    fprintf('Bilevel optimization start: %s\n', char(datetime('now')));

    %% Main loop
    for g = 1:MaxIt
        pop = repmat(empty_individual, lambda, 1);
        for i = 1:lambda
            sampleTag = sprintf('g%02d_s%02d', g, i);
            pop(i).Step     = mvnrnd(zeros(1, nVar), C);
            pop(i).Position = M(g).Position + sigma .* pop(i).Step;
            pop(i).Position = max(VarMin, min(VarMax, pop(i).Position));

            pop(i).Cost     = costFn(pop(i).Position, sampleTag);
            if pop(i).Cost < BestSol.Cost
                BestSol = pop(i);
            end
        end

        Costs = [pop.Cost];
        [~, SortOrder] = sort(Costs);
        pop = pop(SortOrder);
        BestCost(g) = BestSol.Cost;


        fprintf('  Gen %d: best so far = %.6f\n', g, BestCost(g));



        % Per-generation statistics for the convergence plot
        convergedCosts = [pop([pop.Cost] < 1e5).Cost];
        if ~isempty(convergedCosts)
            GenMin(g)    = min(convergedCosts);
            GenMedian(g) = median(convergedCosts);
        else
            GenMin(g)    = NaN;
            GenMedian(g) = NaN;
        end

        % Stagnation-based stopping
        stagnationGens = 50;            
        stagnationTol  = 0.01;
        if g > stagnationGens
            improvement = BestCost(g-stagnationGens) - BestCost(g);
            if improvement < stagnationTol
                fprintf('  Converged: best cost improved by only %.4f over last %d generations.\n', ...
                    improvement, stagnationGens);


                % Log final generation before exit
                cmaesHistory(end+1).generation = g;
                cmaesHistory(end).mean         = M(g).Position;
                cmaesHistory(end).C            = C;
                cmaesHistory(end).sigma        = sigma;
                cmaesHistory(end).samples      = vertcat(pop.Position);
                cmaesHistory(end).sampleCosts  = [pop.Cost]';
                cmaesHistory(end).bestSoFar    = BestSol.Position;
                cmaesHistory(end).bestCostSoFar = BestSol.Cost;
                save(historyFile, 'cmaesHistory');


                BestCost  = BestCost(1:g);
                GenMin    = GenMin(1:g);
                GenMedian = GenMedian(1:g);
                break;
            end
        end

        

        if g == MaxIt, break; end

        % Update mean (weighted recombination of top-mu samples) - unchanged
        M(g+1).Step = zeros(1, nVar);
        for j = 1:mu
            M(g+1).Step = M(g+1).Step + w(j) * pop(j).Step;
        end
        M(g+1).Position = M(g).Position + sigma .* M(g+1).Step;
        M(g+1).Position = max(VarMin, min(VarMax, M(g+1).Position));
        M(g+1).Cost     = NaN;

        %  FIX #1: compute C^{-1/2} via eigendecomposition (NOT Cholesky) 
        
        [Bm, Dm2] = eig(C);
        Dm        = diag(sqrt(max(diag(Dm2), eps)));   
        Cinvhalf  = Bm * (Dm \ Bm.');                  

        ps = (1-cs)*ps + sqrt(cs*(2-cs)*mu_eff) * (M(g+1).Step * Cinvhalf);

        %  FIX #2: σ update without the spurious ^0.3 
       
        sigma = sigma .* exp(cs/ds * (norm(ps)/ENN - 1));
      
        if norm(ps)/sqrt(1-(1-cs)^(2*(g+1))) < hth
            hs = 1;
        else
            hs = 0;
        end
        delta = (1-hs)*cc*(2-cc);
        pc = (1-cc)*pc + hs*sqrt(cc*(2-cc)*mu_eff) * M(g+1).Step;
        C  = (1-c1-cmu)*C + c1*(pc'*pc + delta*C);
        for j = 1:mu
            C = C + cmu * w(j) * pop(j).Step' * pop(j).Step;
        end

        
        [V, E] = eig(C);
        if any(diag(E) < 0)
            E = max(E, 0);
            C = V * E / V;
        end
        

        
        cmaesHistory(end+1).generation    = g;
        cmaesHistory(end).mean            = M(g+1).Position;
        cmaesHistory(end).C               = C;
        cmaesHistory(end).sigma           = sigma;
        cmaesHistory(end).samples         = vertcat(pop.Position);   % lambda × 4
        cmaesHistory(end).sampleCosts     = [pop.Cost]';
        cmaesHistory(end).bestSoFar       = BestSol.Position;
        cmaesHistory(end).bestCostSoFar   = BestSol.Cost;

        save(historyFile, 'cmaesHistory');      


        % ── Save checkpoint with the actual mean (not BestSol) ────────────
        meanPosition = M(g+1).Position;
        save(checkpointFile, 'meanPosition', 'C', 'sigma', 'ps', 'pc', 'BestSol');
        fprintf('  Checkpoint (gen %d): mean=[%s], best=[%s] cost=%.4f\n', ...
                g, num2str(meanPosition, '%.4f '), ...
                num2str(BestSol.Position, '%.4f '), BestSol.Cost);
    end

    fprintf('Bilevel optimization end: %s\n', char(datetime('now')));



    % Final checkpoint
    meanPosition = M(min(MaxIt, length(M))).Position;
    save(checkpointFile, 'meanPosition', 'C', 'sigma', 'ps', 'pc', 'BestSol');
    fprintf('Final checkpoint saved: best position = [%s], best cost = %.6f\n', ...
            num2str(BestSol.Position, '%.4f '), BestSol.Cost);

    % Convergence plot

    figure('Name', 'Bilevel CMA-ES convergence');
    plot(1:length(BestCost), BestCost,  'r-',  'LineWidth', 2); hold on;
    plot(1:length(GenMin),   GenMin,    'b--', 'LineWidth', 1.5);
    plot(1:length(GenMedian),GenMedian, 'k:',  'LineWidth', 1.2);
    xlabel('Generation'); ylabel('Metabolic cost');
    title('CMA-ES convergence');
    legend('Best so far', 'Min in generation', 'Median (converged samples)', ...
        'Location', 'northeast');
    grid on;


end