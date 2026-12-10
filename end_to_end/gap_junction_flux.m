function J = gap_junction_flux(c, phi, G, gj, ion_idx)
%J = gap_junction_flux(c, phi, G, gj, ion_idx)
% Flux density of ion ion_idx through the gap junctions, from the
% prejunctional (c1) to the postjunctional (c2) side. The gap junction
% current G_gap*(phi_pre - phi_post) is divided between the ions by the
% transport numbers t_k = z_k^2 D_k[k]/sum_j z_j^2 D_j[j], with [k] the
% mean of the concentrations on the two sides.
% Each node pair (c1(j), c2(j)) is treated separately (element-wise
% operations), so J(j) depends only on that pair.

c1 = gj.c1(:);
c2 = gj.c2(:);

t_sum = zeros(numel(c1), 1);
for i=1:G.num_c
    t_sum = t_sum + G.z(i)^2*G.D(i)*(c(c1,i)+c(c2,i))/2;
end

t_ion = (G.z(ion_idx)^2*G.D(ion_idx)*(c(c1,ion_idx)+c(c2,ion_idx))/2)./t_sum;

Ggap = (1e9/(gj.A)).*gj.g.*gj.nc;
Igap = Ggap.*(phi(c1)-phi(c2));

J = t_ion.*Igap/(G.z(ion_idx)*G.F);
end
