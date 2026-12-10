function [in_area] = in_cleft(x,y,z, G)
%[in_area] = in_cleft(x,y,z,G)

x = round(x, 6); y = round(y, 6); z = round(z, 6);

in_area = (x > G.Lix+G.Lm).*(x < G.Lix+G.L_cleft+G.Lm).*(y >= G.Ley).*(y <= G.Ley+G.Liy+2*G.Lm).*(z >= G.Lez).*(z <= G.Lez+G.Liz+2*G.Lm);

end
