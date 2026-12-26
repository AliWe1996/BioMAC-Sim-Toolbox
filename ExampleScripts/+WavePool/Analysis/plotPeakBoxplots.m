%======================================================================
%> @file +WavePool/Analysis/plotPeakBoxplots.m
%> @brief Draws per-participant box-and-jitter plots of peak muscle
%>        activations and joint moments, with the per-surfer mean and
%>        95% confidence interval shown next to each box (descriptive
%>        presentation; no significance testing)
%>
%> @author Alexander Weiss
%> @date May, 2026 (revised October 2026: significance brackets replaced
%>       by mean +/- 95% CI)
%======================================================================
% =========================================================================
%  plotPeakBoxplots
%  -------------------------------------------------------------------------
%  Generates two figure files: one for muscle activations, one for moments.
%  Each subplot corresponds to one signal; boxes represent participants.
%  Individual turns are shown as dots, and the diamond with error bar to
%  the right of each box shows the mean and its 95% CI (from peakTable).
%
%  Usage:
%    plotPeakBoxplots(peakTable, scriptDir, 'PeakBoxplots');
% =========================================================================

function plotPeakBoxplots(peakTable, outputDir, resName, plotTable, participantSeries, doPresentation)
% PLOTPEAKBOXPLOTS
%   Box-plots of peak values grouped by participant, split into separate
%   figures for muscle activations and joint moments.
%   Each box shows the distribution across single trials for one participant;
%   individual trial points are overlaid as a jitter plot, and the mean with
%   its 95% CI is drawn beside the box.
%
%   Inputs
%   ------
%   peakTable          – output of analyzePeakActivationsAndMoments
%   outputDir          – directory to write the .pdf figures
%   resName            – base filename (suffixes '_Activations'/'_Moments' added)
%   plotTable          – the same plotTable used in analyzePeakActivationsAndMoments
%   participantSeries  – the same participantSeries array (provides simTrials)

    if isempty(peakTable)
        fprintf('plotPeakBoxplots: peakTable is empty, skipping.\n');
        return;
    end
    if nargin < 6
        doPresentation = 0;
    end

    haveLiveTrials = nargin >= 5 && ~isempty(plotTable) && ~isempty(participantSeries);
    haveCI = all(ismember({'peakTrialMean', 'peakTrialCILow', 'peakTrialCIHigh'}, ...
        peakTable.Properties.VariableNames));

    % Separate by type
    typeGroups   = {'a',                      'moment'};
    typeSuffixes = {'_Activations',           '_Moments'};
    typeYLabels  = {'Peak activation', 'Peak joint moment'};

    for iType = 1:numel(typeGroups)
        currentType = typeGroups{iType};
        typeMask    = peakTable.type == currentType;
        if ~any(typeMask)
            continue;
        end

        subTable     = peakTable(typeMask, :);
        signalNames  = unique(subTable.name, 'stable');
        participants = unique(subTable.participant, 'stable');
        nPart        = numel(participants);
        [signalNamesOrdered, signalTileIdx, nRows] = arrangeSignalsLeftRight(signalNames);

        % Pre-build lookup: signal name -> original plotTable row index
        if haveLiveTrials
            isTargetType = strcmp(plotTable.type, typeGroups{iType});
            targetNames  = string(plotTable.name(isTargetType));
            targetRows   = find(isTargetType);
        end

        % Layout: fixed 2-column left/right arrangement.
        nCols = 2;

        if doPresentation == 1
            nCols = 4;
            nRows = 1;
        end

        % Created invisible so MATLAB does not shrink it to the screen size;
        % this keeps all box-plot figures at the same exported height.
        fig = figure('Color', 'w', 'Units', 'centimeters', 'Visible', 'off');
        fig.Position = [2, 2, 21, 29];%max(22, 4.5*nCols), max(17, 4.5*nRows)];
        if doPresentation == 1
            fig.Position = [2, 2, 16, 9];%21, 29/2];
        end
        tl = tiledlayout(nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

        participantColors = zeros(max(nPart, 1), 3);
        for iPart = 1:nPart
            participantColors(iPart, :) = getWavePoolParticipantStyle(participants(iPart)).color;
        end

        for iSig = 1:numel(signalNamesOrdered)
            ax  = nexttile(tl, signalTileIdx(iSig));
            hold(ax, 'on');

            thisName = signalNamesOrdered(iSig);
            sigMask  = subTable.name == thisName;
            sigRows  = subTable(sigMask, :);

            % Find the plotTable row for this signal (to index into simTrials).
            % With front/rear-leg mapping the anatomical source signal differs
            % per participant, so it is resolved inside the participant loop.
            haveSourceSignal = ismember('sourceSignal', sigRows.Properties.VariableNames);
            plotTableRow = [];
            if haveLiveTrials && ~haveSourceSignal
                rowInTarget = find(targetNames == thisName, 1, 'first');
                if ~isempty(rowInTarget)
                    plotTableRow = targetRows(rowInTarget);
                end
            end

            % ---- Collect per-trial peak vectors per participant ----------
            groupData   = cell(nPart, 1);
            groupTicks  = [];
            groupLabels = {};

            for iPart = 1:nPart
                vals = [];

                if haveLiveTrials && haveSourceSignal
                    plotTableRow = [];
                    srcName = sigRows.sourceSignal(sigRows.participant == participants(iPart));
                    if ~isempty(srcName)
                        rowInTarget = find(targetNames == string(srcName(1)), 1, 'first');
                        if ~isempty(rowInTarget)
                            plotTableRow = targetRows(rowInTarget);
                        end
                    end
                end

                % Primary: extract peak from each individual trial curve
                if ~isempty(plotTableRow)
                    partIdx = find(strcmp({participantSeries.label}, ...
                                          char(participants(iPart))), 1, 'first');
                    if ~isempty(partIdx)
                        trials = participantSeries(partIdx).simTrials{plotTableRow};
                        if ~isempty(trials)
                            trialPeaks = cellfun( ...
                                @(c) max(abs(c(:)), [], 'omitnan'), trials);
                            vals = trialPeaks(isfinite(trialPeaks))';
                            % Debug/QC plot: overlay all raw trial curves for vas_lat_r
                            if strcmp(thisName, 'vas_lat_r')
                                figure(); hold on;
                                for i = 1:size(trials,2)
                                    plot(trials{1,i});
                                end
                            end
                        end
                    end
                end

                % Fallback: use pre-computed summary columns from peakTable
                if isempty(vals)
                    partRows = sigRows(sigRows.participant == participants(iPart), :);
                    if ~isempty(partRows)
                        vals = partRows.peakTrialMean(isfinite(partRows.peakTrialMean));
                        if isempty(vals)
                            vals = partRows.peakOfMeanCurve(isfinite(partRows.peakOfMeanCurve));
                        end
                    end
                end

                groupData{iPart} = vals(:);
            end

            % ---- Draw boxes then overlay jittered dots on top ----------
            hasAnyData = false;
            boxStats   = struct('med',{},'q25',{},'q75',{},'wLow',{},'wHi',{});

            % Pass 1: boxes & whiskers (drawn first so dots sit on top)
            for iPart = 1:nPart
                vals = groupData{iPart};
                if isempty(vals), continue; end
                hasAnyData = true;
                xPos  = iPart;
                color = participantColors(iPart, :);

                % Compute box statistics
                if numel(vals) >= 4
                    q25  = quantileToolboxFree(vals, 0.25);
                    q75  = quantileToolboxFree(vals, 0.75);
                    med  = quantileToolboxFree(vals, 0.50);
                    iqr  = q75 - q25;
                    wCandLow = vals(vals >= q25 - 1.5*iqr);
                    wCandHi  = vals(vals <= q75 + 1.5*iqr);
                    wLow = q25;  if ~isempty(wCandLow), wLow = min(wCandLow); end
                    wHi  = q75;  if ~isempty(wCandHi),  wHi  = max(wCandHi);  end
                else
                    med  = mean(vals);
                    q25  = med - std(vals, 0);
                    q75  = med + std(vals, 0);
                    wLow = min(vals);
                    wHi  = max(vals);
                end
                boxStats(iPart).med  = med;
                boxStats(iPart).q25  = q25;
                boxStats(iPart).q75  = q75;
                boxStats(iPart).wLow = wLow;
                boxStats(iPart).wHi  = wHi;

                bw        = 0.22;   % box half-width (slim boxes)
                edgeColor = color * 0.70;

                % Whisker lines
                plot(ax, [xPos xPos], [wLow q25], '-', ...
                    'Color', edgeColor, 'LineWidth', 1.0);
                plot(ax, [xPos xPos], [q75  wHi], '-', ...
                    'Color', edgeColor, 'LineWidth', 1.0);
                % Whisker caps
                plot(ax, [xPos-bw*0.40 xPos+bw*0.40], [wLow wLow], '-', ...
                    'Color', edgeColor, 'LineWidth', 1.0);
                plot(ax, [xPos-bw*0.40 xPos+bw*0.40], [wHi  wHi],  '-', ...
                    'Color', edgeColor, 'LineWidth', 1.0);
                % IQR box — high transparency so dots show through
                rectangle(ax, 'Position', [xPos-bw, q25, 2*bw, max(q75-q25, eps)], ...
                    'FaceColor', [color, 0.10], ...
                    'EdgeColor', edgeColor, 'LineWidth', 1.2);
                % Median line — drawn solid over box face
                plot(ax, [xPos-bw xPos+bw], [med med], '-', ...
                    'Color', edgeColor, 'LineWidth', 2.2);

                groupTicks(end+1)  = xPos;           %#ok<AGROW>
                groupLabels{end+1} = char(participants(iPart)); %#ok<AGROW>
            end

            % Pass 2: jittered dots drawn on top of boxes
            for iPart = 1:nPart
                vals = groupData{iPart};
                if isempty(vals), continue; end
                xPos  = iPart;
                color = participantColors(iPart, :);
                jitter = (rand(numel(vals), 1) - 0.5) * 0.20;
                scatter(ax, xPos + jitter, vals, 26, color, 'filled', ...
                    'MarkerFaceAlpha', 0.90, 'MarkerEdgeColor', 'w', ...
                    'MarkerEdgeAlpha', 0.60, 'LineWidth', 0.5, ...
                    'HandleVisibility', 'off');
            end

            % Pass 3: mean +/- 95% CI beside each box (descriptive only)
            if haveCI
                ciOffset = 0.36;   % just right of the slim box (half-width 0.22)
                capHalf  = 0.035;
                for iPart = 1:nPart
                    partRows = sigRows(sigRows.participant == participants(iPart), :);
                    if isempty(partRows) || ~isfinite(partRows.peakTrialMean(1))
                        continue;
                    end
                    xm    = iPart + ciOffset;
                    mVal  = partRows.peakTrialMean(1);
                    loVal = partRows.peakTrialCILow(1);
                    hiVal = partRows.peakTrialCIHigh(1);
                    ciColor = participantColors(iPart, :) * 0.60;   % darker shade of surfer colour
                    if isfinite(loVal) && isfinite(hiVal)
                        % CI bar with short caps
                        plot(ax, [xm xm], [loVal hiVal], '-', 'Color', ciColor, ...
                            'LineWidth', 1.8, 'HandleVisibility', 'off');
                        plot(ax, [xm-capHalf xm+capHalf], [loVal loVal], '-', 'Color', ciColor, ...
                            'LineWidth', 1.8, 'HandleVisibility', 'off');
                        plot(ax, [xm-capHalf xm+capHalf], [hiVal hiVal], '-', 'Color', ciColor, ...
                            'LineWidth', 1.8, 'HandleVisibility', 'off');
                    end
                    % Mean: white-filled circle with a coloured ring
                    plot(ax, xm, mVal, 'o', 'MarkerSize', 5.5, ...
                        'MarkerFaceColor', 'w', 'MarkerEdgeColor', ciColor, ...
                        'LineWidth', 1.6, 'HandleVisibility', 'off');
                end
            end

            % ---- Axes cosmetics ----------------------------------------
            cleanName = regexprep(char(thisName), '_front$', ' (front leg)');
            cleanName = regexprep(cleanName, '_rear$', ' (rear leg)');
            cleanName = strrep(cleanName, '_', ' ');
            if doPresentation == 1
                title(ax, cleanName, 'FontSize', 8, 'FontWeight', 'bold', ...
                    'FontName', 'Arial', 'Interpreter', 'none');
            else
                title(ax, cleanName, 'FontSize', 8, 'FontWeight', 'bold', ...
                    'FontName', 'Times New Roman', 'Interpreter', 'none');
            end
            signalUnits = unique(subTable.unit(subTable.name == thisName), 'stable');
            signalUnitLabel = '';
            if ~isempty(signalUnits)
                signalUnitLabel = char(signalUnits(1));
            end
            if isempty(signalUnitLabel)
                yAxisLabel = typeYLabels{iType};
            else
                yAxisLabel = sprintf('%s (%s)', typeYLabels{iType}, signalUnitLabel);
            end

            if doPresentation == 1
                ylabel(ax, yAxisLabel, 'FontSize', 7, 'FontName', 'Arial');
            else
                ylabel(ax, yAxisLabel, 'FontSize', 7, 'FontName', 'Times New Roman');
            end

            if ~isempty(groupTicks)
                set(ax, 'XTick', groupTicks, 'XTickLabel', groupLabels, ...
                    'XTickLabelRotation', 30);
            end
            xlim(ax, [0.55, nPart + 0.55]);
            grid(ax, 'on');
            ax.Box        = 'off';
            ax.TickDir    = 'out';
            ax.LineWidth  = 0.5;
            ax.FontSize   = 7;
            if doPresentation == 1
                ax.FontName = 'Arial';
            else
                ax.FontName   = 'Times New Roman';
            end
            ax.FontWeight = 'bold';

            if ~hasAnyData
                text(ax, 0.5, 0.5, 'No data', 'Units', 'normalized', ...
                    'HorizontalAlignment', 'center', 'FontSize', 8);
            end
        end

        % Legend (participants + mean/CI marker)
        lgdHandles = gobjects(nPart, 1);
        for iPart = 1:nPart
            lgdHandles(iPart) = scatter(nan, nan, 28, participantColors(iPart,:), 'filled');
        end
        lgdLabels = cellstr(participants);
        if haveCI
            lgdHandles(end+1) = plot(nan, nan, 'o-', 'Color', [0.30 0.30 0.30], ...
                'MarkerFaceColor', 'w', 'MarkerSize', 5.5, 'LineWidth', 1.6);
            lgdLabels{end+1} = 'Mean \pm 95% CI';
        end
        if doPresentation == 1
            lgd = legend(lgdHandles, lgdLabels, ...
                'Location', 'southoutside', 'Orientation', 'horizontal', ...
                'Box', 'off', 'FontName', 'Arial', 'FontSize', 7);
        else
            lgd = legend(lgdHandles, lgdLabels, ...
                'Location', 'southoutside', 'Orientation', 'horizontal', ...
                'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', 7);
        end
        lgd.Layout.Tile = 'south';

        % Hide the interactive axes toolbar so it is not captured in the export
        allAx = findall(fig, 'Type', 'axes');
        for iAx = 1:numel(allAx)
            if ~isempty(allAx(iAx).Toolbar)
                allAx(iAx).Toolbar.Visible = 'off';
            end
        end
        drawnow;

        outFile = fullfile(outputDir, [resName, typeSuffixes{iType}, '.pdf']);
        exportgraphics(fig, outFile, 'Resolution', 600, 'ContentType', 'image');
        fig.Visible = 'on';
    end
end


% -------------------------------------------------------------------------
function [orderedSignalNames, tileIdx, nRows] = arrangeSignalsLeftRight(signalNames)
signalNames = string(signalNames(:));
if isempty(signalNames)
    orderedSignalNames = signalNames;
    tileIdx = [];
    nRows = 1;
    return;
end

bases = regexprep(signalNames, '_(l|r|front|rear)$', '');
uniqueBases = unique(bases, 'stable');
orderedSignalNames = strings(0, 1);
tileIdx = zeros(0, 1);
currentRow = 0;

for iBase = 1:numel(uniqueBases)
    currentBaseMask = bases == uniqueBases(iBase);
    currentNames = signalNames(currentBaseMask);

    % Left column: left leg or front leg; right column: right leg or rear leg
    leftMask = endsWith(currentNames, "_l") | endsWith(currentNames, "_front");
    rightMask = endsWith(currentNames, "_r") | endsWith(currentNames, "_rear");
    otherMask = ~(leftMask | rightMask);

    leftNames = currentNames(leftMask);
    rightNames = currentNames(rightMask);
    otherNames = currentNames(otherMask);
    nLocalRows = max([numel(leftNames), numel(rightNames), numel(otherNames), 1]);

    for iLocal = 1:nLocalRows
        currentRow = currentRow + 1;

        if iLocal <= numel(leftNames)
            orderedSignalNames(end + 1, 1) = leftNames(iLocal); %#ok<AGROW>
            tileIdx(end + 1, 1) = (currentRow - 1) * 2 + 1; %#ok<AGROW>
        elseif iLocal <= numel(otherNames)
            orderedSignalNames(end + 1, 1) = otherNames(iLocal); %#ok<AGROW>
            tileIdx(end + 1, 1) = (currentRow - 1) * 2 + 1; %#ok<AGROW>
        end

        if iLocal <= numel(rightNames)
            orderedSignalNames(end + 1, 1) = rightNames(iLocal); %#ok<AGROW>
            tileIdx(end + 1, 1) = (currentRow - 1) * 2 + 2; %#ok<AGROW>
        end
    end
end

nRows = max(currentRow, 1);
end


% -------------------------------------------------------------------------
function q = quantileToolboxFree(x, p)
% QUANTILETOOLBOXFREE  Linear-interpolation quantile, no toolbox needed.
%   Matches the default behaviour of MATLAB's quantile() / prctile().
    x = sort(x(isfinite(x(:))), 'ascend');
    n = numel(x);
    if n == 0,   q = NaN; return; end
    if n == 1,   q = x(1); return; end
    % Map probability to a 1-based fractional index using the same
    % plotting-position formula MATLAB uses: i/(n-1) for n>1
    idx = p * (n - 1) + 1;          % 1-based
    lo  = max(1, floor(idx));
    hi  = min(n, ceil(idx));
    frac = idx - lo;
    q   = x(lo) * (1 - frac) + x(hi) * frac;
end
