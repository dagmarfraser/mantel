function calibration(options)
%CALIBRATION False-positive rate of mantelTest on independent data.
%   calibration() simulates two independent sets of items, so the null
%   hypothesis is true, and reports how often mantelTest rejects at
%   alpha .01, .05, .10 and .50. It prints the summary and saves it, with a
%   manifest, in validation/outputs. Needs Parallel Computing Toolbox for
%   speed only (parfor runs serially without it). Items are independent:
%   this says nothing about spatially autocorrelated data.
%
%   Seeds (docs/README_SeedPractice_v001.md in the PowerLawSimulationPreReg
%   project): a cell is one kind of data, number of items, method and tail.
%   Simulation i of a cell draws from substream cellId*100000 + i of
%   threefry4x64_20, where cellId is built from the cell's identity, not its
%   place in the loop. The full table is given for the first master; the
%   other masters are checked against it, rate by rate, within two binomial
%   standard errors of the difference (by chance about 1 rate in 20 falls
%   outside).
%
%   Options: Masters (default [20261130 1729 271828]), OutName, and
%   MaxSimulations, which caps the simulations per cell for a quick check.
arguments
    options.Masters (1,:) double {mustBeInteger, mustBeNonnegative} = [20261130 1729 271828]
    options.OutName (1,1) string = "calibration"
    options.MaxSimulations (1,1) double {mustBePositive} = Inf
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
nPerm = 199;
% Scenarios: kind of data, number of items, number of simulations.
scenarios = {
    "continuous", 6, 10000
    "continuous", 10, 20000
    "continuous", 30, 20000
    "binary", 6, 10000
    "binary", 8, 4000
    "binary", 10, 20000
    "binary", 20, 20000
    };
alphas = [0.01 0.05 0.10 0.50];
kinds = ["continuous" "binary"];
methods = ["pearson" "spearman"];
tails = ["both" "greater"];

nMasters = numel(options.Masters);
rates = cell(1, nMasters);
manifests = cell(1, nMasters);
for iMaster = 1:nMasters
    master = options.Masters(iMaster);
    rows = cell(0, 1);
    for c = 1:size(scenarios, 1)
        [kind, n, nSim] = scenarios{c, :};
        nSim = min(nSim, options.MaxSimulations);
        for method = methods
            for tail = tails
                % The cell's identity, as digits: kind, n (two digits), method, tail.
                cellId = ((find(kinds == kind)*100 + n)*10 + find(methods == method))*10 + find(tails == tail);
                P = NaN(nSim, 1);
                parfor i = 1:nSim
                    stream = RandStream("threefry4x64_20", "Seed", master);
                    stream.Substream = cellId*100000 + i;
                    P(i) = nullPValue(stream, kind, n, method, tail, nPerm);
                end
                P = P(isfinite(P));
                % The small tolerance counts p-values that equal alpha up to rounding as rejections.
                rejectionRates = mean(P <= alphas + 1e-12, 1);
                rows{end + 1, 1} = {master, kind, n, method, tail, numel(P), rejectionRates, ...
                    cellId, cellId*100000 + 1, cellId*100000 + nSim}; %#ok<AGROW>
            end
        end
    end
    [rates{iMaster}, manifests{iMaster}] = tabulateCells(rows);
end

lines = summaryLines(rates{1}, nPerm);
for iMaster = 2:nMasters
    lines = [lines; agreementLines(rates{1}, rates{iMaster}, alphas)]; %#ok<AGROW>
end
fprintf("%s\n", lines);
writelines(lines, fullfile(here, "outputs", options.OutName + ".txt"));
writetable(vertcat(manifests{:}), fullfile(here, "outputs", options.OutName + "Manifest.csv"));
end

function p = nullPValue(stream, kind, n, method, tail, nPerm)
% One Mantel p-value for two independent sets of n items. The data come from
% stream; mantelTest's own random permutations come from the global stream,
% which is set to the same stream so that they follow the data's draws.
RandStream.setGlobalStream(stream);
if kind == "continuous"
    X = randn(stream, n, 2);
    Y = randn(stream, n, 2);
    [~, p] = mantelTest(X, Y, InputType="observations", Method=method, Tail=tail, NPerm=nPerm);
else
    % Binary: two random two-group labellings; distance 1 between items in different groups.
    g = randi(stream, 2, n, 1);
    h = randi(stream, 2, n, 1);
    [~, p] = mantelTest(double(g ~= g.'), double(h ~= h.'), Method=method, Tail=tail, NPerm=nPerm);
end
end

function [rates, manifest] = tabulateCells(rows)
% One table row per cell, with the rejection rates, and the manifest of substreams.
nCells = numel(rows);
master = zeros(nCells, 1);
kind = strings(nCells, 1);
n = zeros(nCells, 1);
method = strings(nCells, 1);
tail = strings(nCells, 1);
nUsable = zeros(nCells, 1);
rejectionRates = zeros(nCells, 4);
cellId = zeros(nCells, 1);
firstSubstream = zeros(nCells, 1);
lastSubstream = zeros(nCells, 1);
for k = 1:nCells
    [master(k), kind(k), n(k), method(k), tail(k), nUsable(k), rejectionRates(k, :), ...
        cellId(k), firstSubstream(k), lastSubstream(k)] = rows{k}{:};
end
rates = table(kind, n, method, tail, nUsable, rejectionRates, master);
manifest = table(master, kind, n, method, tail, cellId, firstSubstream, lastSubstream);
end

function lines = summaryLines(rates, nPerm)
% The table for one master, in the layout of the earlier output.
lines = sprintf("master %d, NPerm %d where not exact", rates.master(1), nPerm);
lines(end + 1, 1) = sprintf("%-10s %3s %-8s %-7s %6s | rejection rate at .01 .05 .10 .50", ...
    "data", "n", "method", "tail", "N");
for k = 1:height(rates)
    lines(end + 1, 1) = sprintf("%-10s %3d %-8s %-7s %6d | %.4f %.4f %.4f %.4f", rates.kind(k), ...
        rates.n(k), rates.method(k), rates.tail(k), rates.nUsable(k), rates.rejectionRates(k, :)); %#ok<AGROW>
end
end

function lines = agreementLines(first, other, alphas)
% Does each rejection rate of another master lie within two binomial SEs of the first master's?
p = first.rejectionRates;
% The SE of the difference uses the pooled rate, so that a rate of 0 in the first master still has an SE.
pooled = (p.*first.nUsable + other.rejectionRates.*other.nUsable)./(first.nUsable + other.nUsable);
se = sqrt(pooled.*(1 - pooled).*(1./first.nUsable + 1./other.nUsable));
gap = abs(other.rejectionRates - p);
agrees = gap <= 2*se;
lines = sprintf("master %d against %d: %d of %d rejection rates agree within 2 SE; largest gap %.4f", ...
    other.master(1), first.master(1), nnz(agrees), numel(agrees), max(gap, [], "all"));
[iCell, iAlpha] = find(~agrees);
for k = 1:numel(iCell)
    lines(end + 1, 1) = sprintf("  differs: %s n=%d %s %s alpha %.2f: %.4f against %.4f", ...
        first.kind(iCell(k)), first.n(iCell(k)), first.method(iCell(k)), first.tail(iCell(k)), ...
        alphas(iAlpha(k)), other.rejectionRates(iCell(k), iAlpha(k)), ...
        p(iCell(k), iAlpha(k))); %#ok<AGROW>
end
end
