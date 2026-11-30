function oldVersusNew_v001(outName)
%OLDVERSUSNEW_V001 The v1.0.1 defects, shown on v1.0.1 (commit 905e569, from git) and on the current code.
%   Run with matlab -batch; needs git for the old version.
arguments
    outName (1,1) string = "oldVersusNew_v001.txt"
end
here = fileparts(mfilename("fullpath"));
oldDir = tempname;  mkdir(oldDir);  tidy = onCleanup(@() rmdir(oldDir, "s"));
[st, msg] = system(sprintf('git -C "%s" show 905e569:toolbox/mantelTest.m > "%s"', fullfile(here, ".."), fullfile(oldDir, "mantelTest.m")));
if st ~= 0, error("oldVersusNew_v001:git", "%s", msg); end
dirs = {"v1.0.1", oldDir; "current", fullfile(here, "..", "toolbox")};
lines = strings(0, 1);
for v = 1:2
    addpath(dirs{v, 2});  clear mantelTest
    if ~startsWith(which("mantelTest"), dirs{v, 2}) && v == 1, error("oldVersusNew_v001:path", "Wrong mantelTest on path."); end
    lines(end+1) = "=== " + dirs{v, 1}; %#ok<AGROW>
    % 1. Tied data, n = 6, Pearson: exact p against integer arithmetic
    rng(5, "twister");  n = 6;  P = perms(1:n);  M = tril(true(n), -1);  m = nnz(M);
    isId = all(P == (1:n), 2);  N = 0;  nBad = 0;  nLow = 0;  nFalse = 0;  worst = [NaN 0];
    for t = 1:2000
        if mod(t, 2), g = randi(2, n, 1);  h = randi(3, n, 1);  A = double(g ~= g.');  B = double(h ~= h.');
        else, x = randi([0 3], n, 1);  y = randi([0 3], n, 1);  A = abs(x - x.');  B = abs(y - y.'); end
        [r, p] = mantelTest(A, B);
        if isnan(r), continue, end
        a = A(M);  T = zeros(size(P, 1), 1);
        for k = 1:size(P, 1), C = B(P(k, :), P(k, :));  b = C(M);  T(k) = m*sum(a.*b) - sum(a)*sum(b); end
        pRef = mean(abs(T) >= abs(T(isId)));  N = N + 1;
        if abs(p - pRef) > 1e-12
            nBad = nBad + 1;  nLow = nLow + (p < pRef);  nFalse = nFalse + (p <= .05 && pRef > .05);
            if pRef - p > worst(2) - worst(1) || isnan(worst(1)), worst = [p pRef]; end
        end
    end
    lines(end+1) = sprintf("tied, n=6: %d of %d p-values wrong (%d too small); p<=.05 with exact p>.05: %d; worst %.4g against exact %.4g", ...
        nBad, N, nLow, nFalse, worst); %#ok<AGROW>
    % 2. Non-finite input
    rng(1, "twister");  X = rand(20, 1);  Y = rand(20, 1);  Xn = X;  Xn(4) = NaN;
    for meth = ["pearson" "spearman"]
        try, [r, p] = mantelTest(Xn, Y, InputType="observations", Method=meth);  s = sprintf("r=%.4g p=%.4g", r, p);
        catch e, s = "error " + e.identifier; end
        lines(end+1) = "one NaN observation, " + meth + ": " + s; %#ok<AGROW>
    end
    % 3. Constant matrices
    nNum = 0;  nC = 0;
    for val = [0.1 0.3 1/3 0.7 2.2]
        for nn = [5 10 30]
            z = rand(nn, 1);  r = mantelTest(val*(1 - eye(nn)), abs(z - z.'), NPerm=19);
            nC = nC + 1;  nNum = nNum + ~isnan(r);
        end
    end
    lines(end+1) = sprintf("constant matrices: %d of %d returned a number", nNum, nC); %#ok<AGROW>
    rmpath(dirs{v, 2});
end
disp(lines.');  writelines(lines, fullfile(here, "outputs", outName));
end
