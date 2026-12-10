function plot_trace(variable, location, filename, label)
%PLOT_TRACE Plot the time trace of one variable at one point, or averaged
%over one sheet, in a simulation.
%   plot_trace(variable, location, filename)
%   plot_trace(variable, location, filename, label)
%
%   variable: 'phi' (the potential, mV), or the concentration (mM) of
%             'Na', 'K', 'Ca' or 'Cl'
%   location: a point,
%             'pre'     (in the prejunctional cell, at its far end),
%             'pre_ID'  (in the cleft, next to the prejunctional ID
%                        membrane, averaged over the Na channel cluster
%                        nearest the middle of the ID),
%             'post_ID' (the same, next to the postjunctional ID membrane),
%             'post'    (in the postjunctional cell, at its far end),
%             or the average over a sheet in the cleft, over the area of
%             the ID,
%             'pre_ID_avg'  (next to the prejunctional ID membrane),
%             'cleft_avg'   (in the middle of the cleft),
%             'post_ID_avg' (next to the postjunctional ID membrane)
%   filename: the output file of a simulation (written by run_simulation)
%   label:    the legend entry (optional, by default the variable and the
%             location)
%
%   The trace is added to the current axes, so that several variables,
%   locations or simulations can be compared in one plot.
%
%   Examples:
%     file = 'results/16clusters_cleft_15nm_fNa_80_kappa_3.mat';
%     figure
%     plot_trace('phi', 'pre', file)
%     plot_trace('phi', 'post', file)
%
%     figure
%     plot_trace('phi', 'cleft_avg', 'results/16clusters_cleft_15nm_fNa_80_kappa_3.mat', '15 nm')
%     plot_trace('phi', 'cleft_avg', 'results/16clusters_cleft_20nm_fNa_80_kappa_3.mat', '20 nm')

variable = validatestring(variable, {'phi', 'Na', 'K', 'Ca', 'Cl'});
location = validatestring(location, {'pre', 'pre_ID', 'post_ID', 'post', ...
    'pre_ID_avg', 'cleft_avg', 'post_ID_avg'});

labels = struct('phi', '\phi (mV)', 'Na', '[Na^+] (mM)', 'K', '[K^+] (mM)', ...
                'Ca', '[Ca^{2+}] (mM)', 'Cl', '[Cl^-] (mM)');

m = matfile(filename);
G = m.G;
if strcmp(variable, 'phi')
    values = m.phi;
else
    ion = find(strcmp(variable, {'Na', 'K', 'Ca', 'Cl'}));
    values = reshape(m.C(:, ion, :), G.N, []);
end
t = (0:size(values, 2)-1)*G.DT;

if isstruct(G.nodes.(location))
    sheet = G.nodes.(location);
    trace = sheet.w'*values(sheet.idx, :);
else
    trace = values(G.nodes.(location), :);
end

if nargin < 4
    label = sprintf('%s, %s', variable, location);
end

plot(t, trace, 'LineWidth', 1.5, 'DisplayName', label)
hold on
xlabel('t (ms)')
ylabel(labels.(variable))
legend('Interpreter', 'none', 'Location', 'best')
end
