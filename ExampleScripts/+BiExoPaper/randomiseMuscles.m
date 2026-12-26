function model = randomiseMuscles(model, SD)
%RANDOMISEMUSCLES Randomise muscle parameters in place (BioRob 2024 / Dorschky style).
%   SD: 14 x nMusclePairs matrix of normalised deviations (e.g. 0.10*randn(14,8)).
%   Parameters (same order as Gait2dc.getSameRandomParticipant): fmax, lceopt,
%   width, L0, moment arms hip/knee/ankle, kPEE, umax, vmax, tact, tdeact, gmax,
%   arel. Each value = nominal + SD*|nominal|, identical for left and right.
%   Unlike getSameRandomParticipant, the model is modified in place (works for
%   Gait2dc_HumoAnkle) and fmax is not rescaled to body mass (already scaled).
musParam = {'fmax','lceopt','width','L0','dRhip','dRknee','dRankle', ...
    'kPEE','umax','vmax','tact','tdeact','gmax','arel'};
musParamSym = {'dRhip','dRknee','dRankle'; 'dLhip','dLknee','dLank'}';
mus = model.muscles; nominal = mus;
names = mus.Properties.RowNames;
pairs = [];
for r = 1:height(mus)
    if endsWith(names{r}, '_r')
        l = find(strcmp(names, [names{r}(1:end-2) '_l']));
        pairs = [pairs; r l]; %#ok<AGROW>
    end
end
assert(size(SD,1) >= numel(musParam) && size(SD,2) >= size(pairs,1), 'SD too small');
for p = 1:numel(musParam)
    par = musParam{p};
    for m = 1:size(pairs,1)
        r = pairs(m,1); l = pairs(m,2);
        mu = mus.(par)(r);
        mus.(par)(r) = mu + SD(p,m)*abs(mu);
        k = strcmp(musParamSym(:,1), par);
        if any(k), mus.(musParamSym{k,2})(l) = mus.(par)(r);
        else,      mus.(par)(l) = mus.(par)(r); end
    end
end
mus.seeSlack = mus.seeSlack + (mus.L0 - nominal.L0);
model.muscles = mus;
end
