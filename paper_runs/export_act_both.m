for v = ["v3fix","v3mus"]
    setenv('BIEXO_VARIANT', v);
    run(fullfile(fileparts(mfilename('fullpath')),'export_activations_v3.m'));
    clearvars -except v
end
