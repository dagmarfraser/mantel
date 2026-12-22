function calibration(outName)
%CALIBRATION False-positive rate of mantelTest on independent data.
%   Two independent sets of items, so the null hypothesis is true. Each
%   simulation has its own Threefry substream. Needs Parallel Computing
%   Toolbox for speed only (parfor runs serially without it). Items are
%   independent: this says nothing about spatially autocorrelated data.
arguments
    outName (1,1) string = "calibration.txt"
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
seed = 20261130;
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

lines = sprintf("seed %d, NPerm %d where not exact\n%-10s %3s %-8s %-7s %6s | rejection rate at .01 .05 .10 .50", ...
    seed, nPerm, "data", "n", "method", "tail", "N");
disp(lines)
cellIndex = 0;
for c = 1:size(scenarios, 1)
    [kind, n, nSim] = scenarios{c, :};
    for method = ["pearson" "spearman"]
        for tail = ["both" "greater"]
            % Substream (cellIndex - 1)*100000 + i belongs to simulation i of this cell.
            cellIndex = cellIndex + 1;
            P = NaN(nSim, 1);
            parfor i = 1:nSim
                stream = RandStream("Threefry", "Seed", seed);
                stream.Substream = (cellIndex - 1) * 100000 + i;
                RandStream.setGlobalStream(stream);
                P(i) = nullPValue(kind, n, method, tail, nPerm);
            end
            P = P(isfinite(P));
            % The small tolerance counts p-values that equal alpha up to rounding as rejections.
            rejectionRates = mean(P <= alphas + 1e-12, 1);
            line = sprintf("%-10s %3d %-8s %-7s %6d | %.4f %.4f %.4f %.4f", kind, n, method, tail, ...
                numel(P), rejectionRates);
            disp(line);
            lines = lines + newline + line;
        end
    end
end
writelines(lines, fullfile(here, "outputs", outName));
end

function p = nullPValue(kind, n, method, tail, nPerm)
% One Mantel p-value for two independent sets of n items, drawn from the global stream.
if kind == "continuous"
    X = randn(n, 2);
    Y = randn(n, 2);
    [~, p] = mantelTest(X, Y, InputType="observations", Method=method, Tail=tail, NPerm=nPerm);
else
    % Binary: two random two-group labellings; distance 1 between items in different groups.
    g = randi(2, n, 1);
    h = randi(2, n, 1);
    [~, p] = mantelTest(double(g ~= g.'), double(h ~= h.'), Method=method, Tail=tail, NPerm=nPerm);
end
end
