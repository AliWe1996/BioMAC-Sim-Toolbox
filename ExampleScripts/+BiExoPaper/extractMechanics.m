function out = extractMechanics(problem, X, out)
%EXTRACTMECHANICS Scalar device and muscle outcomes from a symmetric half-cycle solution.
%
%   The OCP is solved over half a gait cycle with left/right symmetry, so the
%   full right-leg cycle is [right half, left half]. Sign convention of
%   gait2dc: ankle angle positive = dorsiflexion; the exo moment returned by
%   findExoMoment is negative for plantarflexion, so the assistive
%   (plantarflexion) torque is -Mexo.

try
    problem.objfun(X);
    for k = 1:numel(problem.objectiveTerms)
        switch problem.objectiveTerms(k).name
            case 'trackGRF',          out.objTrackGRF    = problem.objectiveTerms(k).weightedValue;
            case 'trackAngles',       out.objTrackAngles = problem.objectiveTerms(k).weightedValue;
            case 'effortTermMuscles', out.objEffort      = problem.objectiveTerms(k).weightedValue;
        end
    end
catch
end

m  = problem.model;
N  = problem.nNodes;
dur = X(problem.idx.dur);           % half-cycle duration
h  = dur / N;

[Mexo, Pexo] = problem.extractExoMomentPower(X);   % 2 x N (right; left)
tau = -[Mexo(1,:), Mexo(2,:)];                     % plantarflexion assistance, full right cycle
P   =  [Pexo(1,:), Pexo(2,:)];                     % exo power on the right ankle (W)

% Power sign: Pexo = Mexo*qdot. Positive Pexo = work done ON the joint by the
% device in the direction of motion (Mexo and qdot same sign).
[pk, ipk] = max(tau);
out.peakExoTorque  = pk;
out.tPeakExoTorque = 100*(ipk-1)/(2*N);
on = find(tau > 0.1*pk);                          % assistance > 10% of peak (as in Zhang et al. 2017 timing)
if ~isempty(on), out.tOnsetExoTorque = 100*(on(1)-1)/(2*N); out.tOffsetExoTorque = 100*(on(end)-1)/(2*N); end
out.exoNetWork     = sum(P)*h;                % J per stride, one leg
out.exoPosWork     = sum(max(P,0))*h;
out.exoMeanPower   = out.exoNetWork/(2*dur);  % W, one leg

iq = find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_r'));
iql= find(strcmp(m.states.type,'q') & strcmp(m.states.name,'ankle_angle_l'));
S  = X(problem.idx.states);
ank = rad2deg([S(iq,1:N), S(iql,1:N)]);
out.ankleROM          = max(ank) - min(ank);
out.peakDorsiflexion  = max(ank);
out.peakPlantarflexion= -min(ank);

isAct = strcmp(m.states.type,'a');
nm = lower(string(m.states.name));
out.peakSoleusAct  = peakAct(S, isAct, nm, "soleus",   N);
out.peakGastrocAct = peakAct(S, isAct, nm, "gastroc",  N);
out.peakTibAntAct  = peakAct(S, isAct, nm, "tibialis", N);
end

function v = peakAct(S, isAct, nm, key, N)
ir = find(isAct & contains(nm, key) & endsWith(nm, "_r"), 1);
il = find(isAct & contains(nm, key) & endsWith(nm, "_l"), 1);
if isempty(ir) || isempty(il), v = NaN; return; end
v = max([S(ir,1:N), S(il,1:N)]);
end
