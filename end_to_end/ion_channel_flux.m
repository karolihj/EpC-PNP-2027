function [J_rhs, J_factor] = ion_channel_flux(c, G, channel, ion_idx, O)
%[J_rhs, J_factor] = ion_channel_flux(c, G, channel, ion_idx, O)
% Flux density through the channels of a cluster or membrane patch,
% J = g*nc*O*(V - E)/(z*F*A), where V is the membrane potential and E the
% Nernst potential. It is split into J_factor (multiplied by V in the
% implicit scheme) and J_rhs = -E*J_factor (kept on the right-hand side).

E = (G.kB*G.T/(G.z(channel.ion(ion_idx))*G.e))*log(c(channel.m_e,channel.ion(ion_idx))./c(channel.m_i,channel.ion(ion_idx)));

J_factor = (1e9/(G.z(channel.ion(ion_idx))*G.F*channel.A)).*channel.g(ion_idx).*channel.nc.*O;
J_rhs = -E.*(1e9/(G.z(channel.ion(ion_idx))*G.F*channel.A)).*channel.g(ion_idx).*channel.nc.*O;

end
