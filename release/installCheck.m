function installCheck(version)
%INSTALLCHECK Install the built .mltbx, test the installed copy, uninstall.
%   Refuses to run if the toolbox is already installed.
arguments
    version (1,1) string = "2.0.2"
end
root = fileparts(fileparts(mfilename("fullpath")));
guid = "d73ba0cc-44fc-40fd-9f94-622f2be84cc9";
installed = matlab.addons.toolbox.installedToolboxes;
assert(isempty(installed) || ~any(string({installed.Guid}) == guid), "Already installed: not touching it.");

% Take the development copy off the path, so only the installed copy can answer.
pathFolders = strsplit(path, pathsep);
devFolders = pathFolders(startsWith(pathFolders, root));
if ~isempty(devFolders)
    rmpath(devFolders{:});
end
cd(tempdir)
info = matlab.addons.toolbox.installToolbox(fullfile(root, "release", "Mantel Test Toolbox.mltbx"));
uninstall = onCleanup(@() matlab.addons.toolbox.uninstallToolbox(info));
assert(string(info.Version) == version && string(info.Guid) == guid);
copies = string(which("mantelTest", "-all"));
assert(isscalar(copies) && ~startsWith(copies, root), "Another copy is on the path: " + join(copies, ", "));
fprintf("installed %s %s, resolves outside the repository\n", info.Name, info.Version);

% Smoke tests on the installed copy.
g = [1 1 2 2 3 3].';
[r, p] = mantelTest(double(g ~= g.'), double(g ~= g.'));
% 3! * 2^3 = 48 of the 720 relabellings reproduce the grouping.
assert(abs(r - 1) < 1e-12 && abs(p - 48/720) < 1e-12)
try
    mantelTest([0 NaN 1; NaN 0 1; 1 1 0], [0 1 2; 1 0 1; 2 1 0]);
    errorId = "";
catch err
    errorId = string(err.identifier);
end
assert(errorId == "mantelTest:NonFiniteInput");

% The test files that do not read the repository, run against the installed copy.
testFolder = string(tempname);
mkdir(fullfile(testFolder, "tests"));
removeTests = onCleanup(@() rmdir(testFolder, "s"));
copyfile(fullfile(root, "tests", "testMantelTest.m"), fullfile(testFolder, "tests"));
copyfile(fullfile(root, "tests", "testMantelPValues.m"), fullfile(testFolder, "tests"));
copyfile(fullfile(root, "tests", "testRHelpers.m"), fullfile(testFolder, "tests"));
% testFunctionNeedsOnlyBaseMATLAB reads the toolbox folder by path, so it stays out of this run.
suite = matlab.unittest.TestSuite.fromFolder(fullfile(testFolder, "tests"));
suite = suite(~contains({suite.Name}, "testFunctionNeedsOnlyBaseMATLAB"));
results = run(suite);
fprintf("INSTALLED TESTS pass %d fail %d incomplete %d of %d\n", sum([results.Passed]), ...
    sum([results.Failed]), sum([results.Incomplete]), numel(results));
assert(~any([results.Failed]) && any([results.Passed]));

clear removeTests uninstall
installed = matlab.addons.toolbox.installedToolboxes;
assert(isempty(installed) || ~any(string({installed.Guid}) == guid));
fprintf("uninstalled; environment as found\n");
end
