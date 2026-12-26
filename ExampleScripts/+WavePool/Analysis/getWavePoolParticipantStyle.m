function style = getWavePoolParticipantStyle(participantIdentifier)
participantKey = normalizeWavePoolParticipantKey(participantIdentifier);

switch participantKey
    case "regular_frontside"
        style = struct('key', participantKey, 'label', "Regular Frontside", 'color', [0.0000, 0.4470, 0.7410]);
    case "regular_backside"
        style = struct('key', participantKey, 'label', "Regular Backside", 'color', [0.8500, 0.3250, 0.0980]);
    case "goofy_frontside"
        style = struct('key', participantKey, 'label', "Goofy Frontside", 'color', [0.9290, 0.6940, 0.1250]);
    case "goofy_backside"
        style = struct('key', participantKey, 'label', "Goofy Backside", 'color', [0.4660, 0.6740, 0.1880]);
    otherwise
        style = struct('key', "unknown", 'label', string(participantIdentifier), 'color', [0.3500, 0.3500, 0.3500]);
end
end


function participantKey = normalizeWavePoolParticipantKey(participantIdentifier)
participantText = lower(strrep(string(participantIdentifier), '-', ' '));
participantText = replace(participantText, "_", " ");

if contains(participantText, "participant 01") || contains(participantText, "regular frontside")
    participantKey = "regular_frontside";
elseif contains(participantText, "participant 02") || contains(participantText, "regular backside")
    participantKey = "regular_backside";
elseif contains(participantText, "participant 03") || contains(participantText, "goofy frontside")
    participantKey = "goofy_frontside";
elseif contains(participantText, "participant 04") || contains(participantText, "goofy backside")
    participantKey = "goofy_backside";
else
    participantKey = "unknown";
end
end
