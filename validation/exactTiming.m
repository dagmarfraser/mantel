function exactTiming()
%EXACTTIMING Time taken by exact enumeration in mantelTest, by number of items.
%   exactTiming() times mantelTest with Exact="on" at n = 6 to 10, once per n
%   and method. These times are the reason for the two limits in mantelTest:
%   Exact="auto" enumerates up to n = 8, and Exact="on" is refused above
%   n = 10. Both limits are our own choice. At n = 11 there are 11 times as
%   many relabellings as at n = 10.
%
%   Prints the table and saves it in outputs/exactTiming.txt. The times depend
%   on the machine. The data are fixed by rng(1) and do not affect the times.

here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));

nItems = 6:10;
methods = ["pearson", "spearman"];

lines = "MATLAB " + version("-release") + ", " + computer("arch");
lines(end + 1) = "   n | relabellings | pearson, s | spearman, s";

rng(1);
for n = nItems
    x = randn(n, 2);
    y = x + randn(n, 2);
    seconds = zeros(1, numel(methods));
    for m = 1:numel(methods)
        started = tic;
        mantelTest(x, y, InputType="observations", Exact="on", Method=methods(m));
        seconds(m) = toc(started);
    end
    lines(end + 1) = sprintf("%4d | %12d | %10.2f | %11.2f", n, factorial(n), seconds); %#ok<AGROW>
end

fprintf("%s\n", lines);
writelines(lines, fullfile(here, "outputs", "exactTiming.txt"));
end
