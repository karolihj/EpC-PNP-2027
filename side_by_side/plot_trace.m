function plot_trace(variable, point, filename, label)
%PLOT_TRACE Plot the time trace of one variable at one point of a simulation.
%   plot_trace(variable, point, filename)
%   plot_trace(variable, point, filename, label)
%
%   variable: 'phi' (the potential, mV), or the concentration (mM) of
%             'Na', 'K', 'Ca' or 'Cl'
%   point:    'pre'   (in the prejunctional cell, near its far end),
%             'cleft' (the centre of the cleft), or
%             'post'  (in the postjunctional cell, near its far end)
%   filename: the output file of a simulation (written by two_cells_3d)
%   label:    the legend entry (optional, by default the variable and the point)
%
%   The trace is added to the current axes, so that several variables,
%   points or simulations can be compared in one plot.
%
%   Examples:
%     file = 'results/extended_planar_cleft_15nm_fNa_80_kappa_3.csv';
%     figure
%     plot_trace('phi', 'pre', file)
%     plot_trace('phi', 'post', file)
%
%     figure
%     plot_trace('phi', 'cleft', 'results/extended_planar_cleft_15nm_fNa_80_kappa_3.csv', '15 nm')
%     plot_trace('phi', 'cleft', 'results/extended_planar_cleft_20nm_fNa_80_kappa_3.csv', '20 nm')

variable = validatestring(variable, {'phi', 'Na', 'K', 'Ca', 'Cl'});
point = validatestring(point, {'pre', 'cleft', 'post'});

labels = struct('phi', '\phi (mV)', 'Na', '[Na^+] (mM)', 'K', '[K^+] (mM)', ...
                'Ca', '[Ca^{2+}] (mM)', 'Cl', '[Cl^-] (mM)');

data = readtable(filename);
if nargin < 4
    label = sprintf('%s, %s', variable, point);
end

plot(data.t, data.([variable, '_', point]), 'LineWidth', 1.5, 'DisplayName', label)
hold on
xlabel('t (ms)')
ylabel(labels.(variable))
legend('Interpreter', 'none', 'Location', 'best')
end
