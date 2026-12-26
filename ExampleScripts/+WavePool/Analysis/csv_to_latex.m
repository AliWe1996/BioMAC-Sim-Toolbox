%======================================================================
%> @file +WavePool/Analysis/csv_to_latex.m
%> @brief Converts a validation-metrics CSV (Pearson, RMSE, LoA, etc.) into
%>        a formatted LaTeX table with configurable columns and abbreviations
%>
%> @author Alexander Weiss
%> @date Apr, 2026
%======================================================================
%% csv_to_latex.m
% Loads a CSV file in the format shown (participant, type, name, unit, ...)
% and outputs a LaTeX table with selectable columns.
%
% USAGE:
%   1. Set CSV_FILE to your file path.
%   2. Set COLUMNS_TO_INCLUDE to the column names you want in the table.
%   3. Run the script. The LaTeX table is printed to the console and
%      saved to OUTPUT_FILE.

%% ---- USER SETTINGS --------------------------------------------------------

CSV_FILE = '/Users/alexanderweiss/Documents/Code/BioMAC-Sim-Toolbox-Surfing/ExampleScripts/+WavePool/Analysis/PoseVsInertialMetrics.csv';           % Path to your CSV file

% Choose which columns to include and in what order.
% Available columns (from the CSV header):
%   participant, type, name, unit, nFiles, nSamples,
%   Pearson, RMSE, rRMSE, Bias, DiffStd,
%   LoALower, LoAUpper, ProportionalLower, ProportionalUpper
COLUMNS_TO_INCLUDE = { ...
    'name', ...
    'participant', ...
    'Pearson', ...
    'RMSE', ...
    'rRMSE', ...
    'LoALower', ...
    'LoAUpper', ...
    'Bias'
};
 
% Number of decimal places for numeric columns
DECIMAL_PLACES = 4;
 
% Abbreviation map applied to all non-name text columns.
% Format: {'Full string', 'Abbreviation'; ...}
% ABBREVIATIONS = { ...
%     'Regular Frontside',  'RF'; ...
%     'Regular Backside',   'RB'; ...
%     'Goofy Frontside',    'GF'; ...
%     'Goofy Backside',     'GB'; ...
% };

ABBREVIATIONS = { ...
    'Regular Frontside',  'Regular Frontside'; ...
    'Regular Backside',   'Regular Backside'; ...
    'Goofy Frontside',    'Goofy Frontside'; ...
    'Goofy Backside',     'Goofy Backside'; ...
};
 
% Output file for the LaTeX code
OUTPUT_FILE = 'output_table.tex';
 
%% ---- LOAD DATA ------------------------------------------------------------
 
opts = detectImportOptions(CSV_FILE, 'NumHeaderLines', 0);
opts.VariableNamingRule = 'preserve';   % keep original column names
T = readtable(CSV_FILE, opts);
 
fprintf('Loaded %d rows and %d columns from "%s".\n', ...
    height(T), width(T), CSV_FILE);
fprintf('Available columns: %s\n\n', strjoin(T.Properties.VariableNames, ', '));
 
%% ---- VALIDATE COLUMN SELECTION --------------------------------------------
 
allCols = T.Properties.VariableNames;
for k = 1:numel(COLUMNS_TO_INCLUDE)
    if ~ismember(COLUMNS_TO_INCLUDE{k}, allCols)
        error('Column "%s" not found in the CSV. Check COLUMNS_TO_INCLUDE.', ...
            COLUMNS_TO_INCLUDE{k});
    end
end
 
    parts{1} = [upper(parts{1}(1)) parts{1}(2:end)];
    headerCells{k} = ['\textbf{' strjoin(parts, ' ') '}'];
nRows = height(T);
 
% --- Build column-format string (l for text, r for numbers) ----------------
colFmt = '';
for k = 1:nCols
    if isnumeric(T.(COLUMNS_TO_INCLUDE{k}))
        colFmt = [colFmt 'r']; %#ok<AGROW>
    else
        colFmt = [colFmt 'l']; %#ok<AGROW>
    end
end
 
% --- Build header row -------------------------------------------------------
headerCells = cell(1, nCols);
for k = 1:nCols
    raw   = COLUMNS_TO_INCLUDE{k};
    parts = strsplit(raw, '_');
    parts{1} = [upper(parts{1}(1)) parts{1}(2:end)];
    headerCells{k} = ['\textbf{' strjoin(parts, ' ') '}'];
end
headerLine = strjoin(headerCells, ' & ');
 
% --- Assemble lines ---------------------------------------------------------
lines = {};
lines{end+1} = '% Requires: \usepackage{booktabs}  \usepackage{mathptmx}';
lines{end+1} = '\begin{table*}[htbp]';              % table* = full width in twocolumn
lines{end+1} = '    \centering';
lines{end+1} = '    {\fontfamily{ptm}\selectfont';  % Times New Roman
lines{end+1} = '    \caption{Results}';
lines{end+1} = '    \label{tab:results}';
lines{end+1} = ['    \begin{tabular}{' colFmt '}'];
lines{end+1} = '        \toprule';
lines{end+1} = ['        ' headerLine ' \\'];
lines{end+1} = '        \midrule';
 
for i = 1:nRows
    rowCells = cell(1, nCols);
    for k = 1:nCols
        colName = COLUMNS_TO_INCLUDE{k};
        col     = T.(colName);
 
        if isnumeric(col)
            % Numeric array: index with ()
            rowCells{k} = num2str(col(i), ['%.' num2str(DECIMAL_PLACES) 'f']);
 
        else
            % Text column (cell array): index with {}
            val = col{i};
 
            if strcmp(colName, 'name')
                % Convert snake_case to Title Case
                parts = strsplit(val, '_');
                parts = cellfun(@(s) [upper(s(1)) s(2:end)], parts, ...
                    'UniformOutput', false);
                rowCells{k} = strjoin(parts, ' ');
            else
                % Apply abbreviation map
                abbreviated = val;
                for a = 1:size(ABBREVIATIONS, 1)
                    if strcmp(val, ABBREVIATIONS{a, 1})
                        abbreviated = ABBREVIATIONS{a, 2};
                        break;
                    end
                end
%% ---- BUILD LATEX TABLE ----------------------------------------------------
 
% Number of output columns/rows drives all downstream loops below
nCols = numel(COLUMNS_TO_INCLUDE);
                abbreviated = strrep(abbreviated, '%', '\%');
                abbreviated = strrep(abbreviated, '&', '\&');
                rowCells{k} = abbreviated;
            end
        end
    end
    lines{end+1} = ['        ' strjoin(rowCells, ' & ') ' \\'];  %#ok<AGROW>
end
 
lines{end+1} = '        \bottomrule';
lines{end+1} = '    \end{tabular}';
lines{end+1} = '    }';                             % close \fontfamily group
lines{end+1} = '\end{table*}';
 
%% ---- OUTPUT ---------------------------------------------------------------
 
latexStr = strjoin(lines, newline);
 
% Print to console
fprintf('=== LaTeX Table ===\n\n');
disp(latexStr);
 
% Save to file
fid = fopen(OUTPUT_FILE, 'w');
if fid == -1
    warning('Could not open "%s" for writing.', OUTPUT_FILE);
else
    fprintf(fid, '%s\n', latexStr);
    fclose(fid);
    fprintf('\nLaTeX table saved to "%s".\n', OUTPUT_FILE);
end