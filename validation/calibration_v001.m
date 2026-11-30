function calibration_v001(outName)
%CALIBRATION_V001 False-positive rate of mantelTest on independent data.
%   Two independent sets of items, so the null hypothesis is true. Each
%   simulation has its own Threefry substream. Needs Parallel Computing
%   Toolbox for speed only (parfor runs serially without it). Items are
%   independent: this says nothing about spatially autocorrelated data.
arguments
    outName (1,1) string = "calibration_v001.txt"
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
seed = 20261130;
sc = {"continuous", 6, 10000; "continuous", 10, 20000; "continuous", 30, 20000; ...
      "binary", 6, 10000; "binary", 8, 4000; "binary", 10, 20000; "binary", 20, 20000};
lines = sprintf("seed %d, NPerm 199 where not exact\n%-10s %3s %-8s %-7s %6s | rejection rate at .01 .05 .10 .50", ...
    seed, "data", "n", "method", "tail", "N");
disp(lines)
s = 0;
for c = 1:size(sc, 1)
    [kind, n, N] = sc{c, :};
    for m = ["pearson" "spearman"]
        for tl = ["both" "greater"]
            s = s + 1;  P = NaN(N, 1);
            parfor i = 1:N
                st = RandStream("Threefry", "Seed", seed);  st.Substream = (s - 1) * 100000 + i;
                RandStream.setGlobalStream(st);
                if kind == "continuous"
                    X = randn(n, 2);  Y = randn(n, 2);
                    [~, P(i)] = mantelTest(X, Y, InputType="observations", Method=m, Tail=tl, NPerm=199);
                else
                    g = randi(2, n, 1);  h = randi(2, n, 1);
                    [~, P(i)] = mantelTest(double(g ~= g.'), double(h ~= h.'), Method=m, Tail=tl, NPerm=199);
                end
            end
            P = P(isfinite(P));
            line = sprintf("%-10s %3d %-8s %-7s %6d | %.4f %.4f %.4f %.4f", kind, n, m, tl, numel(P), ...
                mean(P <= .01 + 1e-12), mean(P <= .05 + 1e-12), mean(P <= .10 + 1e-12), mean(P <= .50 + 1e-12));
            disp(line);  lines = lines + newline + line;
        end
    end
end
writelines(lines, fullfile(here, "outputs", outName));
end
