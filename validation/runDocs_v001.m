function runDocs_v001(outName)
%RUNDOCS_V001 Run the three shipped documents and the README quick start; save the console output.
arguments
    outName (1,1) string = "documents.txt"
end
here = fileparts(mfilename("fullpath"));
tb = fullfile(here, "..", "toolbox");
addpath(tb);
txt = "";
for d = ["doc/GettingStarted.m" "doc/WhyValidatedAgainstR.m" "examples/IsolationByDistanceWorkedExample.m"]
    out = evalc("runOne(fullfile(tb, d))");
    txt = txt + "--- " + d + newline + string(out) + newline;
    close all
end
readme = fileread(fullfile(here, "..", "README.md"));
block = regexp(readme, '## Quick example\s+```matlab\n(.*?)```', 'tokens', 'once');
txt = txt + "--- README quick example" + newline + string(evalc("runBlock(block{1})"));
fprintf("%s\n", txt);
writelines(txt, fullfile(here, "outputs", outName));
end

function runOne(f)
run(f);
end

function runBlock(code)
eval(code);
end
