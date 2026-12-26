function design = initialDesign(cfg)
%INITIALDESIGN  Build the shared initial design (CHANGE 2).
%
%   design = StableBilevel.initialDesign(cfg)   -> [nInitial x nFree]
%
%   The design depends ONLY on cfg.bo.designSeed, never on the run seed, so
%   every seed of every participant evaluates identical starting points.
%   Seeds then differ only in acquisition-function randomness, which is what
%   makes cross-seed comparison meaningful.
%
%   In the thesis, bayesopt's default of 4 random seed points in a 4-D box
%   left the GP essentially unconstrained early on; different seeds built
%   different surrogates and diverged from there.

n = cfg.bo.nInitial;
d = numel(cfg.bo.freeParams);
lo = cfg.bo.bounds(1);  hi = cfg.bo.bounds(2);

switch lower(cfg.bo.designType)
    case 'sobol'
        % The RNG must be fixed BEFORE scramble(): scramble consumes the
        % ambient random state, so scrambling first makes the "shared"
        % design depend on the run seed after all - exactly the leak that
        % CHANGE 2 exists to remove.
        s = rng; rng(cfg.bo.designSeed);
        p = sobolset(d, 'Skip', 1e3, 'Leap', 1e2);
        p = scramble(p, 'MatousekAffineOwen');
        U = net(p, n);
        rng(s);

    case 'lhs'
        s = rng; rng(cfg.bo.designSeed);
        U = lhsdesign(n, d);
        rng(s);

    case 'random'
        s = rng; rng(cfg.bo.designSeed);
        U = rand(n, d);
        rng(s);

    otherwise
        error('StableBilevel:badDesign', ...
              'Unknown designType "%s"', cfg.bo.designType);
end

design = lo + (hi - lo) * U;

% Always include the default controller so every run has a common anchor and
% the default is directly comparable within each log.
defaultRow = zeros(1, d);
for k = 1:d
    if strcmp(cfg.bo.freeParams{k}, 'concDorsi'), defaultRow(k) = 0.4; end
end
design(1, :) = defaultRow;
end
