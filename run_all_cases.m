function run_all_cases(cases)
%RUN_ALL_CASES  Run the pipeline (main_run_all) for several cases, then make_figures.
%
%   run_all_cases                       2inv, cigreLV, cigreLV4
%   run_all_cases({'2inv'})             only the given cases
%
%   Uses the OPTIONS of main_run_all (phases, forceRerun, useSimulink) for
%   every case; only the case name is set here (environment variable
%   GFM_CASE). Saved phases that are still current are re-used, so after a
%   change to Phase 5 only Phase 5 is recomputed. A case that stops with an
%   error is reported and the next case still runs.

if nargin < 1
    cases = {'2inv', 'cigreLV', 'cigreLV4'};
end
root = fileparts(mfilename('fullpath'));
t0 = tic;
for c = 1:numel(cases)
    fprintf('\n##### run_all_cases: case %s (%d of %d) #####\n', cases{c}, c, numel(cases));
    one_case(root, cases{c});
end
setenv('GFM_CASE', '');
cd(root);
addpath(genpath(root));
fprintf('\n##### run_all_cases: make_figures #####\n');
make_figures
fprintf('\n##### run_all_cases: all done in %.0f min #####\n', toc(t0) / 60);
end

function one_case(root, name)
setenv('GFM_CASE', name);
cd(root);
try
    main_run_all      % a script: its "clear" empties this function's workspace
catch err
    fprintf(2, 'run_all_cases: case %s stopped: %s\n', getenv('GFM_CASE'), err.message);
end
setenv('GFM_CASE', '');
end
