%======================================================================
%> @file +WavePool/Analysis/analyzePeakActivationsAndMoments.m
%> @brief Extracts peak muscle activations and joint moments per surfer and
%>        summarises them descriptively (case-study approach): mean, SD and
%>        95% CI per surfer, plus pairwise Hedges' g with bootstrap CIs.
%>        No inferential tests are performed. Bilateral signals are grouped
%>        by functional leg (front/rear, depending on stance) by default.
%>
%> @author Alexander Weiss
%> @date May, 2026 (revised October 2026: descriptive analysis only,
%>       front/rear-leg mapping)
%======================================================================
% =========================================================================
%  analyzePeakActivationsAndMoments
%  -------------------------------------------------------------------------
%  Rationale (Section 2.5.3)
%  * Only three surfers, each riding a single condition (two frontside, one
%    backside). Condition is therefore confounded with surfer and the turns
%    of one surfer are repeated measures, not independent observations.
%  * Consequently, no hypothesis tests are run. Each surfer is treated as a
%    case: per-trial peaks are summarised as mean +/- SD with a t-based 95%
%    CI of the mean (describing within-session variability of that surfer).
%  * Differences between surfers are expressed as Hedges' g (small-sample
%    bias-corrected standardised mean difference) with percentile bootstrap
%    CIs (resampling turns within each surfer). All effect sizes are
%    reported, with magnitude labels after Hopkins et al. (2009):
%    trivial <0.2, small 0.2-0.6, moderate 0.6-1.2, large 1.2-2.0,
%    very large 2.0-4.0, extremely large >=4.0.
%  * The difference between the two frontside surfers serves as a reference
%    for inter-individual variability. A frontside-vs-backside difference is
%    flagged when |g| exceeds this reference (descriptive flag only).
%  * Leg mapping: with legMapping = "frontRear" (default), signals ending in
%    _l/_r are regrouped into <base>_front and <base>_rear. Regular stance
%    (left foot forward): front = left, rear = right. Goofy stance (right
%    foot forward): front = right, rear = left. The anatomical source signal
%    used for each surfer is stored in the column 'sourceSignal'.
%    Use legMapping = "anatomical" to keep left/right.
%
%  Example call (see plotSurfData.m):
%   [peakTable, pairwiseTable, signalSummaryTable] = analyzePeakActivationsAndMoments( ...
%       plotTable, participantSeries, 0.95, selectedMuscles, selectedJoints, ...
%       participantMetadata, 5000, "frontRear");
% =========================================================================


function [peakTable, pairwiseTable, signalSummaryTable] = analyzePeakActivationsAndMoments( ...
        plotTable, participantSeries, ciLevel, selectedMuscles, selectedJoints, ...
        participantMetadata, nBoot, legMapping)
% ANALYZEPEAKACTIVATIONSANDMOMENTS
%
%   Inputs
%   ------
%   plotTable           - (nSignals x 3 table) columns: type | name | unit
%   participantSeries   - (nParticipants x 1 struct) with fields
%                           .label, .simMean{iRow}, .simTrials{iRow}
%   ciLevel             - confidence level, default 0.95. A value < 0.5 is
%                         interpreted as alpha (old interface), i.e. 0.05 -> 0.95.
%   selectedMuscles     - cell array of muscle names to include; {} = all
%   selectedJoints      - cell array of joint names to include; {} = all
%   participantMetadata - (optional) table with participantId | turnDirection
%                         | stance. If the series cannot be matched to it,
%                         direction/stance are parsed from the series label.
%   nBoot               - number of bootstrap resamples (default 5000)
%   legMapping          - "frontRear" (default) or "anatomical"
%
%   Outputs
%   -------
%   peakTable           - one row per signal x surfer (descriptives + CI)
%   pairwiseTable       - one row per signal x surfer pair (Hedges' g + CI)
%   signalSummaryTable  - one row per signal: reference (frontside pair) |g|
%                         versus the frontside-vs-backside |g| values

    % ------------------------------------------------------------------ %
    %  Defaults                                                            %
    % ------------------------------------------------------------------ %
    if nargin < 3 || isempty(ciLevel),          ciLevel = 0.95;          end
    if ciLevel < 0.5,                            ciLevel = 1 - ciLevel;   end
    if nargin < 4 || isempty(selectedMuscles),  selectedMuscles = {};     end
    if nargin < 5 || isempty(selectedJoints),   selectedJoints  = {};     end
    if nargin < 6,                               participantMetadata = table(); end
    if nargin < 7 || isempty(nBoot),            nBoot = 5000;            end
    if nargin < 8 || isempty(legMapping),       legMapping = "frontRear"; end
    legMapping = string(legMapping);
    bootSeed = 20261013;   % fixed seed -> reproducible bootstrap CIs

    % ------------------------------------------------------------------ %
    %  Identify row indices for activations and moments                   %
    % ------------------------------------------------------------------ %
    isActivation = strcmp(plotTable.type, 'a');
    isMoment     = strcmp(plotTable.type, 'moment');

    if ~isempty(selectedMuscles)
        isActivation = isActivation & ismember(string(plotTable.name), string(selectedMuscles(:)));
    end
    if ~isempty(selectedJoints)
        isMoment = isMoment & ismember(string(plotTable.name), string(selectedJoints(:)));
    end

    allIdx = [find(isActivation); find(isMoment)];

    if isempty(allIdx)
        warning('analyzePeakActivationsAndMoments:NoSignals', ...
            ['No activation or moment signals found with the given filter. ' ...
             'Check selectedMuscles / selectedJoints or plotTable.type values.']);
        peakTable = table(); pairwiseTable = table(); signalSummaryTable = table();
        return;
    end

    nParticipants = numel(participantSeries);

    % Participant labels, turn direction and stance
    partLabel = strings(nParticipants, 1);
    partDir   = strings(nParticipants, 1);
    partStance= strings(nParticipants, 1);
    for iPart = 1:nParticipants
        [partLabel(iPart), partDir(iPart), partStance(iPart)] = ...
            resolveParticipantInfo(participantSeries(iPart), participantMetadata);
    end

    % Signal definitions (front/rear or anatomical), with the plotTable row
    % to use for each participant
    signals  = buildSignalDefinitions(plotTable, allIdx, partStance, legMapping);
    nSignals = numel(signals);

    % ------------------------------------------------------------------ %
    %  Extract per-trial peaks and per-surfer descriptives                 %
    % ------------------------------------------------------------------ %
    nRows = nSignals * nParticipants;
    signalType     = strings(nRows, 1);
    signalName     = strings(nRows, 1);
    signalUnit     = strings(nRows, 1);
    sourceSignal   = strings(nRows, 1);
    participantLbl = strings(nRows, 1);
    turnDirection  = strings(nRows, 1);
    stance         = strings(nRows, 1);
    nTrials        = zeros(nRows, 1);
    peakOfMean     = nan(nRows, 1);
    peakTrialMean  = nan(nRows, 1);
    peakTrialStd   = nan(nRows, 1);
    peakTrialCILow = nan(nRows, 1);
    peakTrialCIHigh= nan(nRows, 1);
    peakTrialMedian= nan(nRows, 1);
    peakTrialMin   = nan(nRows, 1);
    peakTrialMax   = nan(nRows, 1);

    peakData = cell(nSignals, nParticipants);   % per-trial peaks, reused below
    rowPtr = 0;

    for iSig = 1:nSignals
        for iPart = 1:nParticipants
            rowPtr = rowPtr + 1;
            signalType(rowPtr)     = signals(iSig).type;
            signalName(rowPtr)     = signals(iSig).name;
            signalUnit(rowPtr)     = signals(iSig).unit;
            sourceSignal(rowPtr)   = signals(iSig).sources(iPart);
            participantLbl(rowPtr) = partLabel(iPart);
            turnDirection(rowPtr)  = partDir(iPart);
            stance(rowPtr)         = partStance(iPart);

            tableRow = signals(iSig).rows(iPart);
            trialPeaks = [];
            if isfinite(tableRow)
                meanCurve = participantSeries(iPart).simMean{tableRow};
                if ~isempty(meanCurve)
                    peakOfMean(rowPtr) = max(abs(meanCurve), [], 'omitnan');
                end

                trials = participantSeries(iPart).simTrials{tableRow};
                if ~isempty(trials)
                    trialPeaks = cellfun(@(c) max(abs(c(:)), [], 'omitnan'), trials);
                    trialPeaks = trialPeaks(isfinite(trialPeaks));
                    trialPeaks = trialPeaks(:);
                end
            end
            peakData{iSig, iPart} = trialPeaks;

            n = numel(trialPeaks);
            nTrials(rowPtr) = n;
            if n >= 1
                peakTrialMean(rowPtr)   = mean(trialPeaks);
                peakTrialMedian(rowPtr) = quantileLocal(trialPeaks, 0.5);
                peakTrialMin(rowPtr)    = min(trialPeaks);
                peakTrialMax(rowPtr)    = max(trialPeaks);
            end
            if n >= 2
                sd = std(trialPeaks, 0);
                halfWidth = tQuantile((1 + ciLevel) / 2, n - 1) * sd / sqrt(n);
                peakTrialStd(rowPtr)    = sd;
                peakTrialCILow(rowPtr)  = peakTrialMean(rowPtr) - halfWidth;
                peakTrialCIHigh(rowPtr) = peakTrialMean(rowPtr) + halfWidth;
            end
        end
    end

    peakTable = table(signalType, signalName, signalUnit, participantLbl, turnDirection, stance, ...
        sourceSignal, nTrials, peakOfMean, peakTrialMean, peakTrialStd, peakTrialCILow, ...
        peakTrialCIHigh, peakTrialMedian, peakTrialMin, peakTrialMax, ...
        'VariableNames', {'type','name','unit','participant','turnDirection','stance', ...
                          'sourceSignal','nTrials','peakOfMeanCurve','peakTrialMean', ...
                          'peakTrialStd','peakTrialCILow','peakTrialCIHigh', ...
                          'peakTrialMedian','peakTrialMin','peakTrialMax'});

    % ------------------------------------------------------------------ %
    %  Pairwise Hedges' g between surfers (bootstrap CIs)                  %
    % ------------------------------------------------------------------ %
    if nParticipants < 2
        pairwiseTable = table(); signalSummaryTable = table();
        printSummary(peakTable, pairwiseTable, signalSummaryTable, ciLevel, nBoot, legMapping);
        return;
    end

    pairs  = nchoosek(1:nParticipants, 2);
    nPairs = size(pairs, 1);
    nPw    = nSignals * nPairs;

    pwType = strings(nPw,1); pwName = strings(nPw,1); pwUnit = strings(nPw,1);
    pwA = strings(nPw,1);    pwB = strings(nPw,1);
    pwSrcA = strings(nPw,1); pwSrcB = strings(nPw,1);
    pwDirA = strings(nPw,1); pwDirB = strings(nPw,1);
    pwComparison = strings(nPw,1);
    pwNA = zeros(nPw,1); pwNB = zeros(nPw,1);
    pwMeanA = nan(nPw,1); pwMeanB = nan(nPw,1); pwMeanDiff = nan(nPw,1);
    pwG = nan(nPw,1); pwGLow = nan(nPw,1); pwGHigh = nan(nPw,1);
    pwMagnitude = strings(nPw,1);
    pwRefAbsG = nan(nPw,1); pwExceedsRef = false(nPw,1);

    sumType = strings(nSignals,1); sumName = strings(nSignals,1); sumUnit = strings(nSignals,1);
    sumRefAbsG = nan(nSignals,1); sumRefLow = nan(nSignals,1); sumRefHigh = nan(nSignals,1);
    sumMinAbsGFB = nan(nSignals,1); sumMaxAbsGFB = nan(nSignals,1);
    sumExceeds = false(nSignals,1);

    pwPtr = 0;
    for iSig = 1:nSignals
        sigRows = pwPtr + (1:nPairs);

        for iPair = 1:nPairs
            pwPtr = pwPtr + 1;
            a = pairs(iPair, 1);  b = pairs(iPair, 2);
            xA = peakData{iSig, a};  xB = peakData{iSig, b};

            pwType(pwPtr) = signals(iSig).type;
            pwName(pwPtr) = signals(iSig).name;
            pwUnit(pwPtr) = signals(iSig).unit;
            pwA(pwPtr) = partLabel(a);   pwB(pwPtr) = partLabel(b);
            pwSrcA(pwPtr) = signals(iSig).sources(a);
            pwSrcB(pwPtr) = signals(iSig).sources(b);
            pwDirA(pwPtr) = partDir(a);  pwDirB(pwPtr) = partDir(b);
            pwComparison(pwPtr) = classifyComparison(partDir(a), partDir(b));
            pwNA(pwPtr) = numel(xA);     pwNB(pwPtr) = numel(xB);
            if ~isempty(xA), pwMeanA(pwPtr) = mean(xA); end
            if ~isempty(xB), pwMeanB(pwPtr) = mean(xB); end
            pwMeanDiff(pwPtr) = pwMeanA(pwPtr) - pwMeanB(pwPtr);

            rs = RandStream('mt19937ar', 'Seed', bootSeed + 1000 * iSig + iPair);
            [pwG(pwPtr), pwGLow(pwPtr), pwGHigh(pwPtr)] = hedgesGWithBootstrapCI(xA, xB, ciLevel, nBoot, rs);
            pwMagnitude(pwPtr) = interpretHedgesG(pwG(pwPtr));
        end

        % Reference: inter-individual difference between frontside surfers
        refMask = pwComparison(sigRows) == "reference_frontside_pair";
        fbMask  = pwComparison(sigRows) == "frontside_vs_backside";
        sumType(iSig) = signals(iSig).type;
        sumName(iSig) = signals(iSig).name;
        sumUnit(iSig) = signals(iSig).unit;

        if any(refMask)
            refRows = sigRows(refMask);
            [refAbsG, k] = max(abs(pwG(refRows)));   % conservative if >1 pair
            sumRefAbsG(iSig) = refAbsG;
            sumRefLow(iSig)  = pwGLow(refRows(k));
            sumRefHigh(iSig) = pwGHigh(refRows(k));
            pwRefAbsG(sigRows) = refAbsG;
        end
        if any(fbMask)
            fbRows = sigRows(fbMask);
            absG = abs(pwG(fbRows));
            sumMinAbsGFB(iSig) = min(absG);
            sumMaxAbsGFB(iSig) = max(absG);
            if isfinite(sumRefAbsG(iSig))
                pwExceedsRef(fbRows) = absG > sumRefAbsG(iSig);
                sumExceeds(iSig) = all(isfinite(absG)) && min(absG) > sumRefAbsG(iSig);
            end
        end
    end

    pairwiseTable = table(pwType, pwName, pwUnit, pwA, pwB, pwSrcA, pwSrcB, pwDirA, pwDirB, ...
        pwComparison, pwNA, pwNB, pwMeanA, pwMeanB, pwMeanDiff, pwG, pwGLow, pwGHigh, ...
        pwMagnitude, pwRefAbsG, pwExceedsRef, ...
        'VariableNames', {'type','name','unit','participantA','participantB', ...
                          'sourceSignalA','sourceSignalB', ...
                          'turnDirectionA','turnDirectionB','comparison', ...
                          'nA','nB','meanA','meanB','meanDifferenceAminusB', ...
                          'hedgesG','hedgesGCILow','hedgesGCIHigh','effectMagnitude', ...
                          'referenceAbsHedgesG','absGExceedsReference'});

    signalSummaryTable = table(sumType, sumName, sumUnit, sumRefAbsG, sumRefLow, sumRefHigh, ...
        sumMinAbsGFB, sumMaxAbsGFB, sumExceeds, ...
        'VariableNames', {'type','name','unit','referenceAbsHedgesG', ...
                          'referenceHedgesGCILow','referenceHedgesGCIHigh', ...
                          'minAbsHedgesGFrontVsBack','maxAbsHedgesGFrontVsBack', ...
                          'backsideExceedsReference'});

    printSummary(peakTable, pairwiseTable, signalSummaryTable, ciLevel, nBoot, legMapping);
end


% -------------------------------------------------------------------------
function signals = buildSignalDefinitions(plotTable, allIdx, partStance, legMapping)
% Builds the list of analysed signals. Each entry holds the plotTable row
% and anatomical source signal to use for every participant.
    nPart    = numel(partStance);
    allTypes = string(plotTable.type);
    allNames = string(plotTable.name);
    signals  = struct('type', {}, 'name', {}, 'unit', {}, 'rows', {}, 'sources', {});

    useFrontRear = legMapping == "frontRear";
    if useFrontRear && any(~ismember(partStance, ["regular", "goofy"]))
        warning('analyzePeakActivationsAndMoments:UnknownStance', ...
            'Stance unknown for at least one participant; keeping anatomical left/right signals.');
        useFrontRear = false;
    end

    done = strings(0, 1);
    for k = 1:numel(allIdx)
        r   = allIdx(k);
        typ = allTypes(r);
        nm  = allNames(r);
        tok = regexp(char(nm), '^(.*)_(l|r)$', 'tokens', 'once');

        if ~useFrontRear || isempty(tok)
            key = typ + "|" + nm;
            if ismember(key, done), continue; end
            done(end + 1) = key; %#ok<AGROW>
            signals(end + 1) = makeSignal(typ, nm, string(plotTable.unit{r}), ...
                repmat(r, 1, nPart), repmat(nm, 1, nPart)); %#ok<AGROW>
            continue;
        end

        base = string(tok{1});
        key  = typ + "|" + base;
        if ismember(key, done), continue; end
        done(end + 1) = key; %#ok<AGROW>

        for role = ["front", "rear"]
            rows = nan(1, nPart);
            src  = strings(1, nPart);
            for p = 1:nPart
                src(p) = base + "_" + legSide(role, partStance(p));
                hit = find(allTypes == typ & allNames == src(p), 1, 'first');
                if ~isempty(hit)
                    rows(p) = hit;
                end
            end
            unitRow = rows(find(isfinite(rows), 1, 'first'));
            if isempty(unitRow), unitRow = r; end
            signals(end + 1) = makeSignal(typ, base + "_" + role, ...
                string(plotTable.unit{unitRow}), rows, src); %#ok<AGROW>
        end
    end
end


function s = makeSignal(typ, name, unit, rows, sources)
    s = struct('type', typ, 'name', name, 'unit', unit, 'rows', rows, 'sources', sources);
end


function side = legSide(role, stanceValue)
% Regular stance = left foot forward; goofy stance = right foot forward.
    if stanceValue == "regular"
        frontSide = "l";
    else
        frontSide = "r";
    end
    if role == "front"
        side = frontSide;
    elseif frontSide == "l"
        side = "r";
    else
        side = "l";
    end
end


% -------------------------------------------------------------------------
function [label, direction, stanceOut] = resolveParticipantInfo(series, participantMetadata)
% Determine label, turn direction and stance for one participant series.
    label = string(series.label);
    direction = "unknown";
    stanceOut = "unknown";

    % 1) Try to match the series to the metadata table via an ID field
    if istable(participantMetadata) && ~isempty(participantMetadata) && ...
            ismember('participantId', participantMetadata.Properties.VariableNames)
        idFields = {'participantId', 'id', 'name', 'groupName'};
        for iField = 1:numel(idFields)
            if isfield(series, idFields{iField}) && ~isempty(series.(idFields{iField}))
                key = string(series.(idFields{iField}));
                hit = find(string(participantMetadata.participantId) == key, 1, 'first');
                if ~isempty(hit)
                    direction = lower(string(participantMetadata.turnDirection(hit)));
                    if ismember('stance', participantMetadata.Properties.VariableNames)
                        stanceOut = lower(string(participantMetadata.stance(hit)));
                    end
                    return;
                end
            end
        end
    end

    % 2) Fall back to the descriptive label, e.g. "Regular Frontside"
    lowLabel = lower(label);
    if contains(lowLabel, "backside")
        direction = "backside";
    elseif contains(lowLabel, "frontside")
        direction = "frontside";
    end
    if contains(lowLabel, "goofy")
        stanceOut = "goofy";
    elseif contains(lowLabel, "regular")
        stanceOut = "regular";
    end
end


% -------------------------------------------------------------------------
function comparison = classifyComparison(dirA, dirB)
    if dirA == "frontside" && dirB == "frontside"
        comparison = "reference_frontside_pair";
    elseif (dirA == "frontside" && dirB == "backside") || (dirA == "backside" && dirB == "frontside")
        comparison = "frontside_vs_backside";
    elseif dirA == "backside" && dirB == "backside"
        comparison = "backside_pair";
    else
        comparison = "unclassified";
    end
end


% -------------------------------------------------------------------------
function [g, ciLow, ciHigh] = hedgesGWithBootstrapCI(x, y, ciLevel, nBoot, rs)
% Hedges' g (A minus B) with percentile bootstrap CI. Turns are resampled
% with replacement within each surfer (stratified bootstrap).
    g = NaN; ciLow = NaN; ciHigh = NaN;
    x = x(isfinite(x(:)));  y = y(isfinite(y(:)));
    nX = numel(x);  nY = numel(y);
    if nX < 2 || nY < 2
        return;
    end

    g = hedgesGFromMoments(mean(x), mean(y), var(x, 0), var(y, 0), nX, nY);
    if ~isfinite(g) || nBoot < 1
        return;
    end

    bootX = x(randi(rs, nX, nX, nBoot));   % nX x nBoot
    bootY = y(randi(rs, nY, nY, nBoot));   % nY x nBoot
    gBoot = hedgesGFromMoments(mean(bootX, 1), mean(bootY, 1), ...
        var(bootX, 0, 1), var(bootY, 0, 1), nX, nY);
    gBoot = gBoot(isfinite(gBoot));
    if numel(gBoot) < 0.9 * nBoot
        warning('analyzePeakActivationsAndMoments:DegenerateBootstrap', ...
            'More than 10%% of bootstrap resamples were degenerate (zero variance).');
    end
    if ~isempty(gBoot)
        tail = (1 - ciLevel) / 2;
        ciLow  = quantileLocal(gBoot, tail);
        ciHigh = quantileLocal(gBoot, 1 - tail);
    end
end


% -------------------------------------------------------------------------
function g = hedgesGFromMoments(mA, mB, vA, vB, nA, nB)
% Hedges' g = J * (mA - mB) / s_pooled, with the exact small-sample
% correction J = Gamma(df/2) / (sqrt(df/2) * Gamma((df-1)/2)), df = nA+nB-2.
    df = nA + nB - 2;
    sPooled = sqrt(((nA - 1) .* vA + (nB - 1) .* vB) ./ df);
    J = exp(gammaln(df / 2) - gammaln((df - 1) / 2)) / sqrt(df / 2);
    g = J .* (mA - mB) ./ sPooled;
    g(sPooled < eps) = NaN;
end


% -------------------------------------------------------------------------
function label = interpretHedgesG(g)
% Magnitude thresholds after Hopkins et al. (2009), Med Sci Sports Exerc.
    if ~isfinite(g)
        label = "not_available";
        return;
    end
    absG = abs(g);
    if absG < 0.2
        label = "trivial";
    elseif absG < 0.6
        label = "small";
    elseif absG < 1.2
        label = "moderate";
    elseif absG < 2.0
        label = "large";
    elseif absG < 4.0
        label = "very_large";
    else
        label = "extremely_large";
    end
end


% -------------------------------------------------------------------------
function t = tQuantile(p, df)
% Toolbox-free quantile of Student's t distribution for p > 0.5,
% using the inverse regularised incomplete beta function (base MATLAB).
    if df < 1 || ~(p > 0.5 && p < 1)
        t = NaN;
        return;
    end
    x = betaincinv(2 * (1 - p), df / 2, 0.5);
    t = sqrt(df * (1 - x) / x);
end


% -------------------------------------------------------------------------
function q = quantileLocal(x, p)
% Linear-interpolation quantile (matches MATLAB's default), toolbox-free.
    x = sort(x(isfinite(x(:))), 'ascend');
    n = numel(x);
    if n == 0, q = NaN; return; end
    if n == 1, q = x(1); return; end
    idx  = p * (n - 1) + 1;
    lo   = max(1, floor(idx));
    hi   = min(n, ceil(idx));
    frac = idx - lo;
    q    = x(lo) * (1 - frac) + x(hi) * frac;
end


% -------------------------------------------------------------------------
function printSummary(peakTable, pairwiseTable, signalSummaryTable, ciLevel, nBoot, legMapping)
    fprintf('\n=== Peak Activation & Joint Moment Analysis (descriptive) ===\n');
    fprintf('  Signals: %d activations, %d joint moments (leg mapping: %s)\n', ...
        numel(unique(peakTable.name(peakTable.type == "a"))), ...
        numel(unique(peakTable.name(peakTable.type == "moment"))), legMapping);
    fprintf('  Per-surfer mean +/- SD with %.0f%% CI; pairwise Hedges'' g with %d bootstrap resamples.\n', ...
        100 * ciLevel, nBoot);
    fprintf('  No inferential tests performed.\n\n');

    if isempty(signalSummaryTable) || isempty(pairwiseTable)
        return;
    end

    fprintf('  %-22s %-14s %-24s %-10s\n', 'Signal', '|g| reference', '|g| front vs back (min-max)', 'exceeds');
    fprintf('  %s\n', repmat('-', 1, 76));
    for iRow = 1:height(signalSummaryTable)
        fprintf('  %-22s %-14.2f %-6.2f - %-17.2f %-10s\n', ...
            char(signalSummaryTable.name(iRow)), ...
            signalSummaryTable.referenceAbsHedgesG(iRow), ...
            signalSummaryTable.minAbsHedgesGFrontVsBack(iRow), ...
            signalSummaryTable.maxAbsHedgesGFrontVsBack(iRow), ...
            string(signalSummaryTable.backsideExceedsReference(iRow)));
    end
    fprintf('\n');
end
