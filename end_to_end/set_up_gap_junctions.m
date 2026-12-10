function gj = set_up_gap_junctions(G)
%gj = set_up_gap_junctions(G)
% Gap junctions spread evenly over the ID: G.N_gj channels of 100 pS, so
% G_gap = G.N_gj*100 pS. 

gj{1}.g = 100;                   % pS
gj{1}.lx = 2*G.Lm+G.L_cleft;     % nm
gj{1}.ly = G.Liy-2*G.Lm;         % nm
gj{1}.lz = G.Liz-2*G.Lm;         % nm
gj{1}.A = gj{1}.ly*gj{1}.lz;
gj{1}.channel_start_x = G.Lix;
gj{1}.channel_start_y = G.Ley+2*G.Lm;
gj{1}.channel_start_z = G.Lez+2*G.Lm;
gj{1}.nc = G.N_gj;
gj{1}.flux = @gap_junction_flux;
gj{1}.ion = 1:G.num_c;

end
