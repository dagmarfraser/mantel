classdef testMantelPValues < matlab.unittest.TestCase
%TESTMANTELPVALUES p-values, tails, bad input and CompareR behaviour of mantelTest.
%
% Toolbox: mantel
% References here are computed independently of mantelTest: tied integer
% data are ranked by exact integer arithmetic (no tolerance involved), and
% Spearman references use ranks computed by counting.

    properties (TestParameter)
        tail = {"both", "greater", "less"}
        method = {"pearson", "spearman"}
    end

    methods (TestClassSetup)
        function addToolboxPath(testCase)
            toolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox");
            addpath(toolboxDir);
            testCase.addTeardown(@() rmpath(toolboxDir));
        end
    end

    methods (Test)
        function testTiedExactPValueMatchesIntegerArithmetic(testCase, tail)
            rng(5, "twister");
            n = 6;
            allP = perms(1:n);
            for t = 1:60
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
                [r, p] = mantelTest(A, B, Tail=tail);
                if isnan(r)
                    continue
                end
                pRef = integerReference(A, B, allP, tail);
                testCase.verifyEqual(p, pRef, "AbsTol", 1e-12, sprintf("case %d", t));
            end
        end

        function testTiedRandomPValueMatchesIntegerArithmetic(testCase, tail)
            % Same permutations as mantelTest: NPerm successive randperm(n) calls.
            n = 9;
            nPerm = 500;
            g = [1 1 1 1 2 2 2 2 2].';
            h = [1 1 2 1 2 2 1 2 2].';
            A = double(g ~= g.');
            B = double(h ~= h.');
            rng(11, "twister");
            drawn = zeros(nPerm, n);
            for k = 1:nPerm
                drawn(k, :) = randperm(n);
            end
            rng(11, "twister");
            [~, p, info] = mantelTest(A, B, Exact="off", NPerm=nPerm, Tail=tail);
            testCase.verifyEqual(info.nPermUsed, nPerm);
            % integerReference counts the identity once itself.
            pRef = integerReference(A, B, [1:n; drawn], tail);
            testCase.verifyEqual(p, pRef, "AbsTol", 1e-12);
        end

        function testContinuousPValueAllTails(testCase, method, tail)
            % Exact (n=6) and random (n=10) modes, negative and positive association.
            for sgn = [-1 1]
                for n = [6 10]
                    rng(100 + n + sgn, "twister");
                    x = rand(n, 1);
                    y = sgn * x + 0.4 * rand(n, 1);
                    A = abs(x - x.');
                    if sgn > 0
                        B = abs(y - y.');
                    else
                        B = 2 - abs(y - y.');
                        B(1:n+1:end) = 0;
                    end
                    if n == 6
                        P = perms(1:n);
                        P(all(P == (1:n), 2), :) = [];
                    else
                        rng(7, "twister");
                        P = zeros(300, n);
                        for k = 1:300
                            P(k, :) = randperm(n);
                        end
                    end
                    rng(7, "twister");
                    [r, p] = mantelTest(A, B, Method=method, Tail=tail, NPerm=300);
                    [rRef, pRef] = floatReference(A, B, P, method, tail);
                    testCase.verifyEqual(r, rRef, "AbsTol", 1e-10);
                    testCase.verifyEqual(p, pRef, "AbsTol", 1e-12);
                end
            end
        end

        function testDefaultTailIsTwoSided(testCase)
            x = (1:6).';
            A = abs(x - x.');
            B = 10 - A;
            B(1:7:end) = 0;
            [~, pDefault, info] = mantelTest(A, B);
            [~, pBoth] = mantelTest(A, B, Tail="both");
            [~, pGreater] = mantelTest(A, B, Tail="greater");
            testCase.verifyEqual(pDefault, pBoth);
            testCase.verifyEqual(info.tail, "both");
            testCase.verifyLessThan(pDefault, 0.01);
            testCase.verifyEqual(pGreater, 1, "AbsTol", 1e-12);
        end

        function testNonFiniteInputErrors(testCase, method)
            x = (1:8).';
            D = abs(x - x.');
            bad = {NaN, Inf, -Inf};
            for k = 1:numel(bad)
                E = D;
                E(3, 2) = bad{k};
                E(2, 3) = bad{k};
                testCase.verifyError(@() mantelTest(E, D, Method=method), "mantelTest:NonFiniteInput");
                testCase.verifyError(@() mantelTest(D, E, Method=method), "mantelTest:NonFiniteInput");
                y = x;
                y(4) = bad{k};
                testCase.verifyError(@() mantelTest(y, x, InputType="observations", Method=method), ...
                    "mantelTest:NonFiniteInput");
                testCase.verifyError(@() mantelTest(x, y, InputType="observations", Method=method), ...
                    "mantelTest:NonFiniteInput");
            end
            G = D;
            G(3, 2) = NaN;
            testCase.verifyError(@() mantelTest(G, D, Method=method), "mantelTest:NonFiniteInput");
            H = D;
            H(1, 1) = NaN;
            testCase.verifyError(@() mantelTest(H, D, Method=method), "mantelTest:NonFiniteInput");
        end

        function testConstantMatrixIsDegenerate(testCase, method)
            rng(3, "twister");
            for v = [0.1 0.3 1/3 0.7 2.2 1e6/3]
                for n = [5 10 30]
                    C = v * (1 - eye(n));
                    z = rand(n, 1);
                    D = abs(z - z.');
                    [r1, p1] = mantelTest(C, D, Method=method, NPerm=19);
                    [r2, p2] = mantelTest(D, C, Method=method, NPerm=19);
                    testCase.verifyTrue(all(isnan([r1 p1 r2 p2])), sprintf("v=%g n=%d", v, n));
                end
            end
        end

        function testSmallButRealSpreadIsNotDegenerate(testCase)
            x = (1:6).';
            D = 1e6 * (1 - eye(6)) + 1e-3 * abs(x - x.');
            r = mantelTest(D, abs(x - x.'));
            testCase.verifyEqual(r, 1, "AbsTol", 1e-4);
        end

        function testObservationsUseEuclideanDistance(testCase)
            rng(4, "twister");
            X = randn(7, 3);
            Y = randn(7, 2);
            A = zeros(7);
            B = zeros(7);
            for i = 1:7
                for j = 1:7
                    A(i, j) = norm(X(i, :) - X(j, :));
                    B(i, j) = norm(Y(i, :) - Y(j, :));
                end
            end
            [r1, p1] = mantelTest(X, Y, InputType="observations");
            [r2, p2] = mantelTest(A, B);
            testCase.verifyEqual(r1, r2, "AbsTol", 1e-12);
            testCase.verifyEqual(p1, p2, "AbsTol", 1e-12);
        end

        function testDefaultNPermIs999(testCase)
            x = (1:12).';
            D = abs(x - x.');
            [~, ~, info] = mantelTest(D, D);
            testCase.verifyEqual(info.nPermUsed, 999);
        end

        function testRFailureReportsUnavailable(testCase)
            testCase.useFakeRscript("echo boom; exit 1");
            x = (1:6).';
            D = abs(x - x.');
            [~, ~, info] = testCase.verifyWarning( ...
                @() mantelTest(D, D, CompareR=true), "mantelTest:RFailed");
            testCase.verifyFalse(info.rInfo.available);
            testCase.verifyTrue(isnan(info.rInfo.statistic));
        end

        function testStatisticGapIsComputedFromRResult(testCase)
            % Fake R returns statistic 0.5 and p 0.25 into the file the script names.
            body = "f=$(sed -n 's/^write.csv(result_df, ""\([^""]*\)"".*/\1/p' ""$1"")" + newline + ...
                "printf 'statistic,pvalue,pvalueVeganGreater,nperm\n0.5,0.25,0.25,123\n' > ""$f""";
            testCase.useFakeRscript(body);
            x = (1:6).';
            D = abs(x - x.');
            [~, ~, info] = mantelTest(D, D, CompareR=true);
            testCase.verifyTrue(info.rInfo.available);
            testCase.verifyEqual(info.rInfo.statisticGap, 0.5, "AbsTol", 1e-12);
            testCase.verifyEqual(info.rInfo.pValue, 0.25);
            testCase.verifyEqual(info.rInfo.nPermUsed, 123);
        end

        function testLiveRPValueMatchesForEveryTail(testCase, method, tail)
            [status, ~] = system("Rscript -e ""library(vegan)"" 2>&1");
            testCase.assumeEqual(status, 0, "Rscript with vegan not available.");
            % n = 6: both sides enumerate all relabellings. Tied and untied data.
            x = [1 1 2 3 3 5].';
            y = [5 4 4 2 1 1].';
            cases = {abs(x - x.'), abs(y - y.'); ...
                abs(sqrt(x) - sqrt(x.') + 0), abs(y.^1.3 - (y.').^1.3)};
            for k = 1:size(cases, 1)
                [r, p, info] = mantelTest(cases{k, 1}, cases{k, 2}, Method=method, Tail=tail, CompareR=true);
                testCase.assertTrue(info.rInfo.available, info.rInfo.message);
                testCase.verifyEqual(r, info.rInfo.statistic, "AbsTol", 1e-9);
                testCase.verifyEqual(p, info.rInfo.pValue, "AbsTol", 1e-9);
                testCase.verifyEqual(info.rInfo.nPermUsed, 719);
            end
        end

        function testFunctionNeedsOnlyBaseMATLAB(testCase)
            toolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox");
            files = [fullfile(toolboxDir, "mantelTest.m"), ...
                fullfile(toolboxDir, "doc", "GettingStarted.m"), ...
                fullfile(toolboxDir, "doc", "WhyValidatedAgainstR.m"), ...
                fullfile(toolboxDir, "examples", "IsolationByDistanceWorkedExample.m")];
            for f = files
                [~, products] = matlab.codetools.requiredFilesAndProducts(char(f));
                testCase.verifyEqual({products.Name}, {'MATLAB'}, f);
            end
        end
    end

    methods
        function useFakeRscript(testCase, body)
            testCase.assumeFalse(ispc, "Fake Rscript is a shell script.");
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            f = fullfile(fixture.Folder, "Rscript");
            % "-e library(vegan)" succeeds; running a script file executes body.
            writelines(["#!/bin/sh"; "[ ""$1"" = ""-e"" ] && exit 0"; body], f);
            fileattrib(f, "+x");
            originalPath = getenv("PATH");
            testCase.addTeardown(@() setenv("PATH", originalPath));
            setenv("PATH", fixture.Folder + ":" + originalPath);
        end
    end
end

function p = integerReference(A, B, P, tail)
% p-value ordering permutations by m*sum(ab) - sum(a)*sum(b), an integer that
% orders them exactly as Pearson r does. P lists relabellings, one per row,
% including the identity exactly once as the observed case (any further
% identity rows count as permutations).
n = size(A, 1);
M = tril(true(n), -1);
m = nnz(M);
a = A(M);
[i, j] = find(M);
T = zeros(size(P, 1), 1);
for k = 1:size(P, 1)
    q = P(k, :);
    b = B(sub2ind([n n], q(i), q(j)));
    b = b(:);
    T(k) = m * sum(a .* b) - sum(a) * sum(b);
end
isObs = find(all(P == (1:n), 2), 1);
obs = T(isObs);
T(isObs) = [];
switch tail
    case "both"
        hits = abs(T) >= abs(obs);
    case "greater"
        hits = T >= obs;
    case "less"
        hits = T <= obs;
    otherwise
        error("testMantelPValues:tail", "Unknown tail %s.", tail);
end
p = (sum(hits) + 1) / (numel(T) + 1);
end

function [r, p] = floatReference(A, B, P, method, tail)
% Reference for continuous data. P excludes the observed case.
n = size(A, 1);
M = tril(true(n), -1);
a = A(M);
if method == "spearman"
    a = countRank(a);
end
r = correlationAfterRelabelling(a, B, M, 1:n, method);
T = zeros(size(P, 1), 1);
for k = 1:size(P, 1)
    T(k) = correlationAfterRelabelling(a, B, M, P(k, :), method);
end
tol = 1e-10;
switch tail
    case "both"
        hits = abs(T) >= abs(r) - tol;
    case "greater"
        hits = T >= r - tol;
    case "less"
        hits = T <= r + tol;
    otherwise
        error("testMantelPValues:tail", "Unknown tail %s.", tail);
end
p = (sum(hits) + 1) / (numel(T) + 1);
end

function s = correlationAfterRelabelling(a, B, M, q, method)
% Pearson correlation of a with the lower triangle M of B relabelled by q (ranked first for Spearman).
C = B(q, q);
b = C(M);
if method == "spearman"
    b = countRank(b);
end
s = sum((a - mean(a)) .* (b - mean(b))) / sqrt(sum((a - mean(a)).^2) * sum((b - mean(b)).^2));
end

function rk = countRank(x)
% Average rank by counting: (number below) + (number equal + 1)/2.
rk = sum(x.' < x, 2) + (sum(x.' == x, 2) + 1) / 2;
end
