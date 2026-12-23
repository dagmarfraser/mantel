function makeReadmeFigure(outFile)
%MAKEREADMEFIGURE The README picture: the README example, and how its p-value comes about.
%   Left: each pair of sites, with its distance along the river and its difference in species.
%   Right: the correlation after each of the 720 ways of matching the sites up, and the
%   observed one. Saves images/readmeMantel.png unless outFile is given. No random numbers.
arguments
    outFile (1,1) string = fullfile(fileparts(mfilename("fullpath")), "readmeMantel.png")
end
here = fileparts(mfilename("fullpath"));
addpath(fullfile(here, "..", "toolbox"));
km = [0 2 5 9 14 20].';              % the README example
species = [30 24 29 19 23 12].';
D1 = abs(km - km.');
D2 = abs(species - species.');
[r, p] = mantelTest(D1, D2);

% Every relabelling of the second matrix, as mantelTest does it.
pairs = tril(true(6), -1);
orders = perms(1:6);
rShuffled = zeros(size(orders, 1), 1);
for k = 1:size(orders, 1)
    shuffled = D2(orders(k, :), orders(k, :));
    C = corrcoef(D1(pairs), shuffled(pairs));
    rShuffled(k) = C(1, 2);
end
asExtreme = nnz(abs(rShuffled) >= abs(r) - sqrt(eps));
if abs(asExtreme/720 - p) > 1e-12
    error("makeReadmeFigure:p", "The figure and mantelTest disagree on the p-value.");
end

ink = [.15 .15 .15];
mute = [.42 .42 .42];
blue = [.165 .47 .84];
orange = [.92 .41 .20];
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1150 430], 'Theme', 'light');
t = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(t);
scatter(ax, D1(pairs), D2(pairs), 60, blue, 'filled')
styleAxes(ax, "The 15 pairs of sites", "distance along the river (km)", "difference in number of species")

ax = nexttile(t);
histogram(ax, rShuffled, -1:0.1:1, 'FaceColor', [.75 .75 .75], 'EdgeColor', 'w', 'FaceAlpha', 1)
xline(ax, r, '-', compose("observed, r = %.2f", r), 'Color', orange, 'LineWidth', 3, 'FontSize', 12, ...
    'LabelHorizontalAlignment', 'left', 'LabelColor', ink);
styleAxes(ax, compose("Sites shuffled: %d of 720 as extreme, p = %.3f", asExtreme, p), ...
    "correlation after shuffling", "number of shuffles")
exportgraphics(f, outFile, 'Resolution', 140, 'Padding', 20)
close(f)

    function styleAxes(ax, heading, xText, yText)
        ax.FontSize = 12;
        ax.TickDir = 'out';
        ax.Box = 'off';
        ax.XColor = mute;
        ax.YColor = mute;
        title(ax, heading, 'FontSize', 15, 'Color', ink, 'FontWeight', 'normal')
        xlabel(ax, xText)
        ylabel(ax, yText)
    end
end
