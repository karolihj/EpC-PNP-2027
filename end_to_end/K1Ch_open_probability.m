function kiss = K1Ch_open_probability(G, V_m, ci, ce)
%kiss = K1Ch_open_probability(G, V_m, ci, ce)
% Open probability of the K1 channels, from Grandi et al. (2010). It is 1
% when G.K1_always_open is set (in the resting state computation).

if isfield(G, 'K1_always_open') && G.K1_always_open
    kiss = ones(length(V_m), 1);
else
    K_i = ci(:,2);
    K_e = ce(:,2);

    ek = (G.kB*G.T/(G.z(2)*G.e))*log(K_e./K_i);

    aki = 1.02./(1 + 7.35454251046e-07*exp(0.2385*V_m - 0.2385*ek));
    bki = (0.762624006506*exp(0.08032*V_m - 0.08032*ek) +...
        1.15340563519e-16*exp(0.06175*V_m - 0.06175*ek))./(1 +...
        0.0867722941577*exp(0.5143*ek - 0.5143*V_m));
    kiss = aki./(aki + bki).*sqrt(K_e/5.4);
end

end
