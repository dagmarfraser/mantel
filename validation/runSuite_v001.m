function results = runSuite_v001(outName)
%RUNSUITE_V001 Run the whole test suite and save the per-test table.
%   Run with matlab -batch from a fresh session: testToolboxSelfContained
%   resets the path.
arguments
    outName (1,1) string = "suite.txt"
end
here = fileparts(mfilename("fullpath"));
results = runtests(fullfile(here, "..", "tests"));
t = table(string({results.Name})', [results.Passed]', [results.Failed]', [results.Incomplete]', ...
    'VariableNames', ["test" "passed" "failed" "incomplete"]);
txt = sprintf("MATLAB %s, %s\n(columns: passed failed incomplete)\n", version, computer);
for k = 1:height(t)
    txt = txt + sprintf("%-90s %d %d %d\n", t.test(k), t.passed(k), t.failed(k), t.incomplete(k));
end
txt = txt + sprintf("PASS %d  FAIL %d  INCOMPLETE %d  of %d\n", sum(t.passed), sum(t.failed), sum(t.incomplete), height(t));
fid = fopen(fullfile(here, "outputs", outName), "w");  fprintf(fid, "%s", txt);  fclose(fid);
fprintf("PASS %d  FAIL %d  INCOMPLETE %d  of %d\n", sum(t.passed), sum(t.failed), sum(t.incomplete), height(t));
disp(t.test(t.failed))
end
