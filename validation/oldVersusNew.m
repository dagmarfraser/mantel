function oldVersusNew(oldFile, outName)
%OLDVERSUSNEW The v1.0.1 defects, shown on v1.0.1 and on the current code.
%   oldVersusNew(oldFile) runs four checks on mantelTest as released in
%   v1.0.1 and on the current toolbox, and saves the lines it prints in
%   validation/outputs. oldFile is mantelTest.m from v1.0.1 (commit 905e569),
%   written out from the shell beforehand (git is not run from MATLAB):
%
%       git -C <repo> show 905e569:toolbox/mantelTest.m > /tmp/mantelTest.m
%
%   Seeds: each check sets its own fixed rng seed (5, then 1, with the
%   twister generator) so that both versions see the same input. The
%   result is a count of differences, not an estimate, so one seed is used.
%   The fourth check has no random numbers. The fault it shows was still in v1.1.0.
arguments
    oldFile (1,1) string {mustBeFile}
    outName (1,1) string = "oldVersusNew.txt"
end
here = fileparts(mfilename("fullpath"));

% mantelTest.m must keep its own name, so the old copy goes in a folder of its own.
oldDir = tempname();
mkdir(oldDir);
removeOldDir = onCleanup(@() rmdir(oldDir, "s"));
copyfile(oldFile, fullfile(oldDir, "mantelTest.m"));

versions = ["v1.0.1" "current"];
folders = [string(oldDir) string(fullfile(here, "..", "toolbox"))];
lines = strings(0, 1);
for v = 1:numel(versions)
    addpath(folders(v));
    clear mantelTest
    if v == 1 && ~startsWith(which("mantelTest"), folders(v))
        error("oldVersusNew:path", "Wrong mantelTest on path.");
    end
    % The checks run in this order: each continues the random stream of the one before.
    lines = [lines; "=== " + versions(v)]; %#ok<AGROW>
    lines = [lines; checkTiedData()]; %#ok<AGROW>
    lines = [lines; checkNonFiniteInput()]; %#ok<AGROW>
    lines = [lines; checkConstantMatrices()]; %#ok<AGROW>
    lines = [lines; checkUnitOfMeasurement()]; %#ok<AGROW>
    rmpath(folders(v));
end
disp(lines);
writelines(lines, fullfile(here, "outputs", outName));
end

function line = checkTiedData()
% Tied data at n = 6, Pearson: mantelTest's exact p against a reference that orders all
% relabellings by an integer (m*sum(a.*b) - sum(a)*sum(b)), so no tolerance is involved.
rng(5, "twister");
n = 6;
allPerms = perms(1:n);
lowerMask = tril(true(n), -1);
m = nnz(lowerMask);
isIdentity = all(allPerms == (1:n), 2);
nCompared = 0;
nWrong = 0;
nTooSmall = 0;
nFalsePositive = 0;
worst = [NaN 0];   % [p from mantelTest, exact p] of the largest shortfall
for t = 1:2000
    % Odd cases: group-membership matrices; even cases: small integer distances.
    if mod(t, 2)
        g = randi(2, n, 1);
        h = randi(3, n, 1);
        A = double(g ~= g.');
        B = double(h ~= h.');
    else
        x = randi([0 3], n, 1);
        y = randi([0 3], n, 1);
        A = abs(x - x.');
        B = abs(y - y.');
    end
    [r, p] = mantelTest(A, B);
    if isnan(r)
        continue
    end
    a = A(lowerMask);
    T = zeros(size(allPerms, 1), 1);
    for k = 1:size(allPerms, 1)
        C = B(allPerms(k, :), allPerms(k, :));
        b = C(lowerMask);
        T(k) = m * sum(a .* b) - sum(a) * sum(b);
    end
    pExact = mean(abs(T) >= abs(T(isIdentity)));
    nCompared = nCompared + 1;
    if abs(p - pExact) > 1e-12
        nWrong = nWrong + 1;
        nTooSmall = nTooSmall + (p < pExact);
        nFalsePositive = nFalsePositive + (p <= 0.05 && pExact > 0.05);
        if pExact - p > worst(2) - worst(1) || isnan(worst(1))
            worst = [p pExact];
        end
    end
end
line = sprintf("tied, n=6: %d of %d p-values wrong (%d too small); p<=.05 with exact p>.05: %d; " + ...
    "worst %.4g against exact %.4g", nWrong, nCompared, nTooSmall, nFalsePositive, worst);
end

function lines = checkNonFiniteInput()
% One NaN among 20 observations: v1.0.1 returned a result, the current code stops.
rng(1, "twister");
X = rand(20, 1);
Y = rand(20, 1);
xWithNaN = X;
xWithNaN(4) = NaN;
lines = strings(2, 1);
methodNames = ["pearson" "spearman"];
for k = 1:numel(methodNames)
    try
        [r, p] = mantelTest(xWithNaN, Y, InputType="observations", Method=methodNames(k));
        result = sprintf("r=%.4g p=%.4g", r, p);
    catch err
        result = "error " + err.identifier;
    end
    lines(k) = "one NaN observation, " + methodNames(k) + ": " + result;
end
end

function line = checkConstantMatrices()
% Matrices whose off-diagonal entries are all equal have no correlation to test. This draws
% from the stream left by checkNonFiniteInput, as the original single script did.
nReturned = 0;
nCases = 0;
for value = [0.1 0.3 1/3 0.7 2.2]
    for n = [5 10 30]
        z = rand(n, 1);
        r = mantelTest(value * (1 - eye(n)), abs(z - z.'), NPerm=19);
        nCases = nCases + 1;
        nReturned = nReturned + ~isnan(r);
    end
end
line = sprintf("constant matrices: %d of %d returned a number", nReturned, nCases);
end

function line = checkUnitOfMeasurement()
% Spearman must not depend on the unit. In x/10 some equal distances differ by rounding error.
x = (0:9).';
y = [0.3 1.9 1.2 3.8 3.1 6.0 5.2 7.7 7.9 9.4].';
spearman = @(v) mantelTest(v, y, InputType="observations", Method="spearman", NPerm=19);
line = sprintf("Spearman r with x, x*0.1 and x/10: %.6f %.6f %.6f", spearman(x), spearman(x*0.1), spearman(x/10));
end
