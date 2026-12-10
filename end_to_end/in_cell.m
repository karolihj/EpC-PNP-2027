function [in_area] = in_cell(x,y,z,G)
%[in_area] = in_cell(x,y,z,G)

x = round(x, 6); y = round(y, 6); z = round(z, 6);

in_left = (x < G.Lix).*(y > G.Ley + G.Lm).*(y < G.Ley + G.Lm + G.Liy).*(z > G.Lez + G.Lm).*(z < G.Lez + G.Lm + G.Liz);

in_right = (x > G.Lix+2*G.Lm+G.L_cleft).*(y > G.Ley + G.Lm).*(y < G.Ley + G.Lm + G.Liy).*(z > G.Lez + G.Lm).*(z < G.Lez + G.Lm + G.Liz);

in_area = in_left + in_right;

end
