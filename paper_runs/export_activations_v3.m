% Muscle activations (right leg, full gait cycle) for all participants and the
% unpowered / default / group / personal v3 solutions -> results_paper_v3/figdata/activations.csv
if isempty(getenv('BIEXO_VARIANT')), setenv('BIEXO_VARIANT','v3'); end
R = fileparts(fileparts(mfilename('fullpath'))); cd(R); addpath(genpath(R));
cfg = BiExoPaper.config(); P = cfg.participants;
A = table();
for i = 1:numel(P)
    id = P(i).id;
    files = {'unpowered', fullfile(cfg.paths.results, id, 'sim2_unpowered.mat'); ...
             'default',   fullfile(cfg.paths.results, id, ['res_' id '_default.mat']); ...
             'group',     fullfile(cfg.paths.results, id, ['res_cross_group_on_' id '.mat']); ...
             'personal',  fullfile(cfg.paths.results, id, ['res_cross_opt' id '_on_' id '.mat'])};
    for k = 1:size(files,1)
        if ~isfile(files{k,2}), continue; end
        evalc('L = load(files{k,2}); r = L.result;');
        pr = r.problem; m = pr.model; N = pr.nNodes; S = r.X(pr.idx.states);
        nm = string(m.states.name); isA = strcmp(m.states.type,'a');
        mus = erase(nm(isA & endsWith(nm,"_r")), "_r");
        for j = 1:numel(mus)
            ir = find(isA & nm == mus(j) + "_r", 1); il = find(isA & nm == mus(j) + "_l", 1);
            a = [S(ir,1:N), S(il,1:N)]';
            A = [A; table(repmat(string(id),2*N,1), repmat(string(files{k,1}),2*N,1), repmat(mus(j),2*N,1), 100*(0:2*N-1)'/(2*N), a, ...
                'VariableNames', {'participant','condition','muscle','gc_pct','activation'})]; %#ok<AGROW>
        end
    end
    fprintf('[%s] done\n', id);
end
writetable(A, fullfile(cfg.paths.results,'figdata','activations.csv'));
disp('ACT DONE')
