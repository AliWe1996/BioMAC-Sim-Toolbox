for v = ["v3fix","v3mus"]
    setenv('BIEXO_VARIANT', v); setenv('BIEXO_NOFIGS','1');
    run(fullfile(fileparts(mfilename('fullpath')),'ms_finalize.m'));
    clearvars -except v
end
