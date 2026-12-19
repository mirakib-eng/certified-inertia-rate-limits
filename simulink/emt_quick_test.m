function emt_quick_test(Tsim, pp, caseName)
%EMT_QUICK_TEST  Short EMT run: how fast is it, and where do the signals go?
%   emt_quick_test(0.2, 2)    0.2 s with source polarity 2 (2-inverter case)
if nargin < 1 || isempty(Tsim), Tsim = 0.2; end
if nargin < 2 || isempty(pp), pp = 2; end
if nargin < 3 || isempty(caseName), caseName = '2inv'; end
root = fileparts(fileparts(mfilename('fullpath')));
S0 = load(fullfile(root, 'results', caseName, 'phase0.mat'), 'S');
P  = feval(['params_' caseName]);
o  = struct('name', 'GFM_quick', 'Tsim', Tsim, 'cvsPlusPort', pp, 'save', false, ...
            'scopes', false, 'tidy', false);
mdl = build_GFM_microgrid(P, S0.S.eq, o);
t0 = tic;
so = sim(mdl, 'CaptureErrors', 'on');
el = toc(t0);
fprintf('polarity %d: %.3f s simulated in %.1f s. %s\n', pp, Tsim, el, so.ErrorMessage);
for i = 1:P.nInv
    ts = so.get(sprintf('meas%d', i));
    if isempty(ts), continue, end
    d = squeeze(ts.Data);
    if size(d, 1) ~= numel(ts.Time), d = d.'; end
    fprintf('  inv%d at t = %.3f s: f %.4f Hz, P %.3f, Q %.3f, |V| %.3f   (model: P %.3f, Q %.3f, |V| %.3f)\n', ...
            i, ts.Time(end), P.base.fb * d(end, 1), d(end, 2), d(end, 3), d(end, 4), ...
            S0.S.eq.summary.invP(i), S0.S.eq.summary.invQ(i), S0.S.eq.summary.invV(i));
end
close_system(mdl, 0);
end
