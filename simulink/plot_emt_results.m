function fig = plot_emt_results(out, fb)
%PLOT_EMT_RESULTS  Plot frequency, P, Q and |v_c| of every inverter.
%
%   plot_emt_results(out)        after   out = sim('GFM_microgrid')
%                                or after pressing Run in Simulink
%   plot_emt_results(out, 60)    for a 60 Hz system (default 50)

if nargin < 2
    fb = 50;
end
names = out.who;
names = sort(names(startsWith(names, 'meas')));
if isempty(names)
    error('GFM:plot', 'No meas<i> signals found in out. Run the model first.');
end

ttl = {'Frequency [Hz]', 'P [pu]', 'Q [pu]', '|v_c| [pu]'};
fig = figure('Name', 'GFM microgrid EMT results');
for k = 1:4
    subplot(2, 2, k);
    hold on;
    grid on;
    for i = 1:numel(names)
        m = out.get(names{i});
        d = squeeze(m.Data);
        if size(d, 1) ~= numel(m.Time)
            d = d.';
        end
        y = d(:, k);
        if k == 1
            y = fb * y;
        end
        plot(m.Time, y, 'DisplayName', sprintf('INV%s', names{i}(5:end)));
    end
    title(ttl{k});
    xlabel('t [s]');
    legend('show', 'Location', 'best');
end
end
