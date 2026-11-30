function out = buildToolbox_v001(version)
%BUILDTOOLBOX_V001 Package toolbox/ as release/Mantel Test Toolbox.mltbx (saved build script).
%   Same GUID as v1.0.x, minimum release R2025a. The .mltbx is ignored by
%   git; attach it to the GitHub Release.
arguments
    version (1,1) string = "1.1.0"
end
root = fileparts(fileparts(mfilename('fullpath')));
tb = fullfile(root, 'toolbox');
o = matlab.addons.toolbox.ToolboxOptions(tb, "a7eff1ab-1404-4275-83e0-2b1d86647c4a");
o.ToolboxName    = "Mantel Test Toolbox";
o.ToolboxVersion = version;
o.Summary        = "Mantel test (Mantel, 1967): permutation-based correlation of two distance/dissimilarity matrices.";
o.Description    = "A small, standalone toolbox for the Mantel test: a permutation test for correlation between two " + ...
    "distance/dissimilarity matrices on the same items. Pearson or Spearman, two-sided or one-tailed, exact " + ...
    "enumeration at small n. Version 1.1.0 corrects p-values: versions up to 1.0.1 could give p-values that were " + ...
    "too small on tied data, and an apparently significant p for NaN or Inf input. Tested against R's " + ...
    "vegan::mantel(), with optional live comparison via CompareR=true (untested on Windows). Needs MATLAB only.";
o.AuthorName    = "Dagmar Scott Fraser";
o.AuthorEmail   = "d.s.fraser@bham.ac.uk";
o.AuthorCompany = "University of Birmingham";
o.MinimumMatlabRelease = "R2025a";
o.ToolboxFiles = o.ToolboxFiles(~endsWith(o.ToolboxFiles, ".DS_Store"));
o.ToolboxMatlabPath = [string(tb), fullfile(tb, "doc"), fullfile(tb, "examples")];
o.ToolboxGettingStartedGuide = fullfile(tb, "doc", "GettingStarted.m");
o.OutputFile = fullfile(root, 'release', 'Mantel Test Toolbox.mltbx');
matlab.addons.toolbox.packageToolbox(o);
out = o.OutputFile;
fprintf('Built v%s, min %s, %d files\n', version, o.MinimumMatlabRelease, numel(o.ToolboxFiles));
disp(erase(o.ToolboxFiles(:), root))
end
