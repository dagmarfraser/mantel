function runDocs(outName)
%RUNDOCS Run the three shipped documents and the README quick start; save the console output.
arguments
    outName (1,1) string = "documents.txt"
end
here = fileparts(mfilename("fullpath"));
toolboxFolder = fullfile(here, "..", "toolbox");
addpath(toolboxFolder);
txt = "";
documents = ["doc/GettingStarted.m" "doc/WhyValidatedAgainstR.m" "examples/IsolationByDistanceWorkedExample.m"];
for d = documents
    out = evalc("runOne(fullfile(toolboxFolder, d))");
    txt = txt + "--- " + d + newline + string(out) + newline;
    close all
end
readme = fileread(fullfile(here, "..", "README.md"));
block = regexp(readme, '## Quick example\s+```matlab\n(.*?)```', 'tokens', 'once'); %#ok<NASGU> used by evalc below
txt = txt + "--- README quick example" + newline + string(evalc("runBlock(block{1})"));
fprintf("%s\n", txt);
writelines(txt, fullfile(here, "outputs", outName));
end

function runOne(f)
% A function of its own, so the document's variables do not mix with this script's.
run(f);
end

function runBlock(code)
% eval is the point here: the README's code block is run exactly as a reader would paste it.
eval(code);
end
