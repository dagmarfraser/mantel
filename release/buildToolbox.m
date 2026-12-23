function out = buildToolbox(version)
%BUILDTOOLBOX Package toolbox/ as release/Mantel Test Toolbox.mltbx (saved build script).
%   The ID is the one File Exchange holds for this toolbox; it refuses any other.
%   Minimum release R2025a. The .mltbx is ignored by git; attach it to the GitHub Release.
arguments
    version (1,1) string = "2.0.1"
end
root = fileparts(fileparts(mfilename("fullpath")));
toolboxFolder = fullfile(root, "toolbox");
options = matlab.addons.toolbox.ToolboxOptions(toolboxFolder, "d73ba0cc-44fc-40fd-9f94-622f2be84cc9");
options.ToolboxName    = "Mantel Test Toolbox";
options.ToolboxVersion = version;
options.Summary        = "Mantel test (Mantel, 1967): permutation-based correlation of two " + ...
    "distance/dissimilarity matrices.";
options.Description    = "A small, standalone toolbox for the Mantel test: a permutation test for " + ...
    "correlation between two distance/dissimilarity matrices on the same items. Pearson or Spearman, " + ...
    "two-sided or one-tailed, exact enumeration at small n. Version 2.0.0 corrects Spearman results on " + ...
    "distances that are tied except for rounding error; version 1.1.0 corrected p-values on tied data and " + ...
    "for NaN or Inf input. Tested against R's vegan::mantel(), with optional live comparison via " + ...
    "CompareR=true (untested on Windows). Needs MATLAB only.";
options.AuthorName    = "Dagmar Scott Fraser";
options.AuthorEmail   = "d.s.fraser@bham.ac.uk";
options.AuthorCompany = "University of Birmingham";
options.MinimumMatlabRelease = "R2025a";
options.ToolboxFiles = options.ToolboxFiles(~endsWith(options.ToolboxFiles, ".DS_Store"));
options.ToolboxMatlabPath = [string(toolboxFolder), fullfile(toolboxFolder, "doc"), ...
    fullfile(toolboxFolder, "examples")];
options.ToolboxGettingStartedGuide = fullfile(toolboxFolder, "doc", "GettingStarted.m");
options.OutputFile = fullfile(root, "release", "Mantel Test Toolbox.mltbx");
matlab.addons.toolbox.packageToolbox(options);
out = options.OutputFile;
fprintf("Built v%s, min %s, %d files\n", version, options.MinimumMatlabRelease, numel(options.ToolboxFiles));
disp(erase(options.ToolboxFiles(:), root))
end
