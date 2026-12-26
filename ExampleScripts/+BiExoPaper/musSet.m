function SD = musSet(cfg, P)
%MUSSET Participant-specific randomised muscle-parameter deviations (v3mus).
%   SD = BiExoPaper.musSet(cfg, P) returns [] if cfg.inner.musSDLevel is 0, otherwise a
%   14 x 8 matrix for BiExoPaper.randomiseMuscles, drawn with seed musSeed + P.num
%   (identical in every stage; the caller's random-number state is restored).
SD = [];
if ~isfield(cfg.inner,'musSDLevel') || cfg.inner.musSDLevel <= 0, return; end
st = rng; rng(cfg.inner.musSeed + P.num, 'twister');
SD = cfg.inner.musSDLevel*randn(14,8);
rng(st);
end
