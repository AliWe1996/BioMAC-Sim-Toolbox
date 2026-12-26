function T = collectJobs(jobDir)
%COLLECTJOBS Gather all job outputs of a folder into one table.
d = dir(fullfile(jobDir, '*.mat'));
outs = cell(numel(d),1);
for k = 1:numel(d)
    S = load(fullfile(d(k).folder, d(k).name)); outs{k} = S.out;
end
if isempty(outs), T = table(); return; end
T = struct2table([outs{:}], 'AsArray', true);
end
