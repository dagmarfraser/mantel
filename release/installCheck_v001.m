function installCheck_v001(version)
%INSTALLCHECK_V001 Install the built .mltbx, test the installed copy, uninstall.
%   Refuses to run if the toolbox is already installed.
arguments, version (1,1) string = "1.1.0", end
root = fileparts(fileparts(mfilename('fullpath')));
guid = "a7eff1ab-1404-4275-83e0-2b1d86647c4a";
t = matlab.addons.toolbox.installedToolboxes;
assert(isempty(t) || ~any(string({t.Guid}) == guid), "Already installed: not touching it.");
p = strsplit(path, pathsep); dev = p(startsWith(p, root)); if ~isempty(dev), rmpath(dev{:}); end
cd(tempdir)
info = matlab.addons.toolbox.installToolbox(fullfile(root, 'release', 'Mantel Test Toolbox.mltbx'));
clean = onCleanup(@() matlab.addons.toolbox.uninstallToolbox(info));
assert(string(info.Version) == version && string(info.Guid) == guid);
assert(~startsWith(string(which("mantelTest")), root), "development copy on path");
fprintf("installed %s %s, resolves outside the repository\n", info.Name, info.Version);
g = [1 1 2 2 3 3].'; [r, pv] = mantelTest(double(g ~= g.'), double(g ~= g.'));
assert(abs(r - 1) < 1e-12 && abs(pv - 48/720) < 1e-12)      % 3! * 2^3 relabellings reproduce the grouping
try, mantelTest([0 NaN 1; NaN 0 1; 1 1 0], [0 1 2; 1 0 1; 2 1 0]); id = ""; catch e, id = string(e.identifier); end
assert(id == "mantelTest:NonFiniteInput");
d = string(tempname); mkdir(fullfile(d, "tests")); copyfile(fullfile(root, "tests", "testMantelTest.m"), fullfile(d, "tests"));
copyfile(fullfile(root, "tests", "testMantelPValues.m"), fullfile(d, "tests"));
% testFunctionNeedsOnlyBaseMATLAB reads the toolbox folder by path, so it stays out of this run.
s = matlab.unittest.TestSuite.fromFolder(fullfile(d, "tests"));
s = s(~contains({s.Name}, "testFunctionNeedsOnlyBaseMATLAB"));
R = run(s);
fprintf("INSTALLED TESTS pass %d fail %d incomplete %d of %d\n", sum([R.Passed]), sum([R.Failed]), sum([R.Incomplete]), numel(R));
assert(~any([R.Failed])); rmdir(d, "s");
clear clean
t = matlab.addons.toolbox.installedToolboxes;
assert(isempty(t) || ~any(string({t.Guid}) == guid)); fprintf("uninstalled; environment as found\n");
end
