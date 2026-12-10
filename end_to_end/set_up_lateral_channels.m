function channels = set_up_lateral_channels(G)
%channels = set_up_lateral_channels(G)
% Set up channels on the lateral membranes of each cell: K1, Na , CaL and to.

dx_min = 0.5;
lx_length = 8.5;

% Potassium channels prejunctional cell (upper)
channels{1}.lx = G.Lix - lx_length - dx_min;  % nm
channels{1}.ly = G.Lm;                        % nm
channels{1}.lz = G.Liz;                       % nm
channels{1}.coordinate = 'y';
channels{1}.direction = 'ie';
channels{1}.A = channels{1}.lx*channels{1}.lz;
channels{1}.channel_start_x = dx_min;
channels{1}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{1}.channel_start_z = G.Lez+G.Lm;
channels{1}.g = 5;               % pS
channels{1}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{1}.flux = @ion_channel_flux;
channels{1}.ion = 2;
channels{1}.open = true;
channels{1}.num_states = 0;
channels{1}.init_states = [];
channels{1}.open_func = @K1Ch_open_probability;

% Potassium channels prejunctional cell (lower)
channels{2}.lx = G.Lix - lx_length - dx_min;  % nm
channels{2}.ly = G.Lm;                        % nm
channels{2}.lz = G.Liz;                       % nm
channels{2}.coordinate = 'y';
channels{2}.direction = 'ei';
channels{2}.A = channels{2}.lx*channels{2}.lz;
channels{2}.channel_start_x = dx_min;
channels{2}.channel_start_y = G.Ley;
channels{2}.channel_start_z = G.Lez+G.Lm;
channels{2}.g = 5;       % pS
channels{2}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{2}.flux = @ion_channel_flux;
channels{2}.ion = 2;
channels{2}.open = true;
channels{2}.num_states = 0;
channels{2}.init_states = [];
channels{2}.open_func = @K1Ch_open_probability;

% Potassium channels prejunctional cell (low)
channels{3}.lx = G.Lix - lx_length - dx_min;  % nm
channels{3}.ly = G.Liy;       % nm
channels{3}.lz = G.Lm;        % nm
channels{3}.coordinate = 'z';
channels{3}.direction = 'ei';
channels{3}.A = channels{3}.lx*channels{3}.ly;
channels{3}.channel_start_x = dx_min;
channels{3}.channel_start_y = G.Ley+G.Lm;
channels{3}.channel_start_z = G.Lez;
channels{3}.g = 5;               % pS
channels{3}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{3}.flux = @ion_channel_flux;
channels{3}.ion = 2;
channels{3}.open = true;
channels{3}.num_states = 0;
channels{3}.init_states = [];
channels{3}.open_func = @K1Ch_open_probability;

% Potassium channels prejunctional cell (high)
channels{4}.lx = G.Lix - lx_length - dx_min;  % nm
channels{4}.ly = G.Liy;                       % nm
channels{4}.lz = G.Lm;                        % nm
channels{4}.coordinate = 'z';
channels{4}.direction = 'ie';
channels{4}.A = channels{4}.lx*channels{4}.ly;
channels{4}.channel_start_x = dx_min;
channels{4}.channel_start_y = G.Ley+G.Lm;
channels{4}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{4}.g = 5;               % pS
channels{4}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{4}.flux = @ion_channel_flux;
channels{4}.ion = 2;
channels{4}.open = true;
channels{4}.num_states = 0;
channels{4}.init_states = [];
channels{4}.open_func = @K1Ch_open_probability;

% Potassium channels postjunctional cell (upper)
channels{5}.lx = G.Lix - lx_length - dx_min;  % nm
channels{5}.ly = G.Lm;                        % nm
channels{5}.lz = G.Liz;                       % nm
channels{5}.coordinate = 'y';
channels{5}.direction = 'ie';
channels{5}.A = channels{5}.lx*channels{5}.lz;
channels{5}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{5}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{5}.channel_start_z = G.Lez+G.Lm;
channels{5}.g = 5;               % pS
channels{5}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{5}.flux = @ion_channel_flux;
channels{5}.ion = 2;
channels{5}.open = true;
channels{5}.num_states = 0;
channels{5}.init_states = [];
channels{5}.open_func = @K1Ch_open_probability;

% Potassium channels postjunctional cell (lower)
channels{6}.lx = G.Lix - lx_length - dx_min;  % nm
channels{6}.ly = G.Lm;                        % nm
channels{6}.lz = G.Liz;                       % nm
channels{6}.coordinate = 'y';
channels{6}.direction = 'ei';
channels{6}.A = channels{6}.lx*channels{6}.lz;
channels{6}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{6}.channel_start_y = G.Ley;
channels{6}.channel_start_z = G.Lez+G.Lm;
channels{6}.g = 5;               % pS
channels{6}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{6}.flux = @ion_channel_flux;
channels{6}.ion = 2;
channels{6}.open = true;
channels{6}.num_states = 0;
channels{6}.init_states = [];
channels{6}.open_func = @K1Ch_open_probability;

% Potassium channels postjunctional cell (low)
channels{7}.lx = G.Lix - lx_length - dx_min;  % nm
channels{7}.ly = G.Liy;                       % nm
channels{7}.lz = G.Lm;                        % nm
channels{7}.coordinate = 'z';
channels{7}.direction = 'ei';
channels{7}.A = channels{7}.lx*channels{7}.ly;
channels{7}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{7}.channel_start_y = G.Ley+G.Lm;
channels{7}.channel_start_z = G.Lez;
channels{7}.g = 5;               % pS
channels{7}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{7}.flux = @ion_channel_flux;
channels{7}.ion = 2;
channels{7}.open = true;
channels{7}.num_states = 0;
channels{7}.init_states = [];
channels{7}.open_func = @K1Ch_open_probability;

% Potassium channels postjunctional cell (high)
channels{8}.lx = G.Lix - lx_length - dx_min;  % nm
channels{8}.ly = G.Liy;                       % nm
channels{8}.lz = G.Lm;                        % nm
channels{8}.coordinate = 'z';
channels{8}.direction = 'ie';
channels{8}.A = channels{8}.lx*channels{8}.ly;
channels{8}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{8}.channel_start_y = G.Ley+G.Lm;
channels{8}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{8}.g = 5;               % pS
channels{8}.nc = 1100*(1-G.fK1); % the rest are at the ID
channels{8}.flux = @ion_channel_flux;
channels{8}.ion = 2;
channels{8}.open = true;
channels{8}.num_states = 0;
channels{8}.init_states = [];
channels{8}.open_func = @K1Ch_open_probability;

% Bulk Sodium channels prejunctional cell (upper)
channels{9}.lx = G.Lix - lx_length - dx_min;  % nm
channels{9}.ly = G.Lm;                        % nm
channels{9}.lz = G.Liz;                       % nm
channels{9}.coordinate = 'y';
channels{9}.direction = 'ie';
channels{9}.A = channels{9}.lx*channels{9}.lz;
channels{9}.channel_start_x = dx_min;
channels{9}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{9}.channel_start_z = G.Lez+G.Lm;
channels{9}.g = 20;       % pS
channels{9}.nc = (1-G.fNa)*144500/2/4;
channels{9}.flux = @ion_channel_flux;
channels{9}.ion = 1;
channels{9}.open = false;
channels{9}.num_states = 3;
channels{9}.init_states = [0; 0.67; 0.67];
channels{9}.rhs_states = @NaCh_kinetics;
channels{9}.open_func = @NaCh_open_probability;

% Bulk Sodium channels prejunctional cell (lower)
channels{10}.lx = G.Lix - lx_length - dx_min;  % nm
channels{10}.ly = G.Lm;                        % nm
channels{10}.lz = G.Liz;                       % nm
channels{10}.coordinate = 'y';
channels{10}.direction = 'ei';
channels{10}.A = channels{10}.lx*channels{10}.lz;
channels{10}.channel_start_x = dx_min;
channels{10}.channel_start_y = G.Ley;
channels{10}.channel_start_z = G.Lez+G.Lm;
channels{10}.g = 20;       % pS
channels{10}.nc = (1-G.fNa)*144500/2/4;
channels{10}.flux = @ion_channel_flux;
channels{10}.ion = 1;
channels{10}.open = false;
channels{10}.num_states = 3;
channels{10}.init_states = [0; 0.67; 0.67];
channels{10}.rhs_states = @NaCh_kinetics;
channels{10}.open_func = @NaCh_open_probability;

% Bulk Sodium channels prejunctional cell (low)
channels{11}.lx = G.Lix - lx_length - dx_min;  % nm
channels{11}.ly = G.Liy;                       % nm
channels{11}.lz = G.Lm;                        % nm
channels{11}.coordinate = 'z';
channels{11}.direction = 'ei';
channels{11}.A = channels{11}.lx*channels{11}.ly;
channels{11}.channel_start_x = dx_min;
channels{11}.channel_start_y = G.Ley+G.Lm;
channels{11}.channel_start_z = G.Lez;
channels{11}.g = 20;       % pS
channels{11}.nc = (1-G.fNa)*144500/2/4;
channels{11}.flux = @ion_channel_flux;
channels{11}.ion = 1;
channels{11}.open = false;
channels{11}.num_states = 3;
channels{11}.init_states = [0; 0.67; 0.67];
channels{11}.rhs_states = @NaCh_kinetics;
channels{11}.open_func = @NaCh_open_probability;

% Bulk Sodium channels prejunctional cell (high)
channels{12}.lx = G.Lix - lx_length - dx_min;  % nm
channels{12}.ly = G.Liy;                       % nm
channels{12}.lz = G.Lm;                        % nm
channels{12}.coordinate = 'z';
channels{12}.direction = 'ie';
channels{12}.A = channels{12}.lx*channels{12}.ly;
channels{12}.channel_start_x = dx_min;
channels{12}.channel_start_y = G.Ley+G.Lm;
channels{12}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{12}.g = 20;       % pS
channels{12}.nc = (1-G.fNa)*144500/2/4;
channels{12}.flux = @ion_channel_flux;
channels{12}.ion = 1;
channels{12}.open = false;
channels{12}.num_states = 3;
channels{12}.init_states = [0; 0.67; 0.67];
channels{12}.rhs_states = @NaCh_kinetics;
channels{12}.open_func = @NaCh_open_probability;

% Bulk Sodium channels postjunctional cell (upper)
channels{13}.lx = G.Lix - lx_length - dx_min;  % nm
channels{13}.ly = G.Lm;                        % nm
channels{13}.lz = G.Liz;                       % nm
channels{13}.coordinate = 'y';
channels{13}.direction = 'ie';
channels{13}.A = channels{13}.lx*channels{13}.lz;
channels{13}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{13}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{13}.channel_start_z = G.Lez+G.Lm;
channels{13}.g = 20;       % pS
channels{13}.nc = (1-G.fNa)*144500/2/4;
channels{13}.flux = @ion_channel_flux;
channels{13}.ion = 1;
channels{13}.open = false;
channels{13}.num_states = 3;
channels{13}.init_states = [0; 0.67; 0.67];
channels{13}.rhs_states = @NaCh_kinetics;
channels{13}.open_func = @NaCh_open_probability;

% Bulk Sodium channels postjunctional cell (lower)
channels{14}.lx = G.Lix - lx_length - dx_min;  % nm
channels{14}.ly = G.Lm;                        % nm
channels{14}.lz = G.Liz;                       % nm
channels{14}.coordinate = 'y';
channels{14}.direction = 'ei';
channels{14}.A = channels{14}.lx*channels{14}.lz;
channels{14}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{14}.channel_start_y = G.Ley;
channels{14}.channel_start_z = G.Lez+G.Lm;
channels{14}.g = 20;       % pS
channels{14}.nc = (1-G.fNa)*144500/2/4;
channels{14}.flux = @ion_channel_flux;
channels{14}.ion = 1;
channels{14}.open = false;
channels{14}.num_states = 3;
channels{14}.init_states = [0; 0.67; 0.67];
channels{14}.rhs_states = @NaCh_kinetics;
channels{14}.open_func = @NaCh_open_probability;

% Bulk Sodium channels postjunctional cell (low)
channels{15}.lx = G.Lix - lx_length - dx_min;  % nm
channels{15}.ly = G.Liy;                       % nm
channels{15}.lz = G.Lm;                        % nm
channels{15}.coordinate = 'z';
channels{15}.direction = 'ei';
channels{15}.A = channels{15}.lx*channels{15}.ly;
channels{15}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{15}.channel_start_y = G.Ley+G.Lm;
channels{15}.channel_start_z = G.Lez;
channels{15}.g = 20;       % pS
channels{15}.nc = (1-G.fNa)*144500/2/4;
channels{15}.flux = @ion_channel_flux;
channels{15}.ion = 1;
channels{15}.open = false;
channels{15}.num_states = 3;
channels{15}.init_states = [0; 0.67; 0.67];
channels{15}.rhs_states = @NaCh_kinetics;
channels{15}.open_func = @NaCh_open_probability;

% Bulk Sodium channels postjunctional cell (high)
channels{16}.lx = G.Lix - lx_length - dx_min;  % nm
channels{16}.ly = G.Liy;                       % nm
channels{16}.lz = G.Lm;                        % nm
channels{16}.coordinate = 'z';
channels{16}.direction = 'ie';
channels{16}.A = channels{16}.lx*channels{16}.ly;
channels{16}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{16}.channel_start_y = G.Ley+G.Lm;
channels{16}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{16}.g = 20;       % pS
channels{16}.nc =  (1-G.fNa)*144500/2/4;
channels{16}.flux = @ion_channel_flux;
channels{16}.ion = 1;
channels{16}.open = false;
channels{16}.num_states = 3;
channels{16}.init_states = [0; 0.67; 0.67];
channels{16}.rhs_states = @NaCh_kinetics;
channels{16}.open_func = @NaCh_open_probability;

% Bulk Calcium channels prejunctional cell (upper)
channels{17}.lx = G.Lix - lx_length - dx_min;  % nm
channels{17}.ly = G.Lm;                        % nm
channels{17}.lz = G.Liz;                       % nm
channels{17}.coordinate = 'y';
channels{17}.direction = 'ie';
channels{17}.A = channels{17}.lx*channels{17}.lz;
channels{17}.channel_start_x = dx_min;
channels{17}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{17}.channel_start_z = G.Lez+G.Lm;
channels{17}.g = 8;       % pS
channels{17}.nc = 2000/2/4;
channels{17}.flux = @ion_channel_flux;
channels{17}.ion = 3;
channels{17}.open = false;
channels{17}.num_states = 3;
channels{17}.init_states = [0; 1; 0];
channels{17}.rhs_states = @CaCh_kinetics;
channels{17}.open_func = @CaCh_open_probability;

% Bulk Calcium channels prejunctional cell (lower)
channels{18}.lx = G.Lix - lx_length - dx_min;  % nm
channels{18}.ly = G.Lm;                        % nm
channels{18}.lz = G.Liz;                       % nm
channels{18}.coordinate = 'y';
channels{18}.direction = 'ei';
channels{18}.A = channels{18}.lx*channels{18}.lz;
channels{18}.channel_start_x = dx_min;
channels{18}.channel_start_y = G.Ley;
channels{18}.channel_start_z = G.Lez+G.Lm;
channels{18}.g = 8;       % pS
channels{18}.nc = 2000/2/4;
channels{18}.flux = @ion_channel_flux;
channels{18}.ion = 3;
channels{18}.open = false;
channels{18}.num_states = 3;
channels{18}.init_states = [0; 1; 0];
channels{18}.rhs_states = @CaCh_kinetics;
channels{18}.open_func = @CaCh_open_probability;

% Bulk Calcium channels prejunctional cell (low)
channels{19}.lx = G.Lix - lx_length - dx_min;  % nm
channels{19}.ly = G.Liy;                       % nm
channels{19}.lz = G.Lm;                        % nm
channels{19}.coordinate = 'z';
channels{19}.direction = 'ei';
channels{19}.A = channels{19}.lx*channels{19}.ly;
channels{19}.channel_start_x = dx_min;
channels{19}.channel_start_y = G.Ley+G.Lm;
channels{19}.channel_start_z = G.Lez;
channels{19}.g = 8;       % pS
channels{19}.nc = 2000/2/4;
channels{19}.flux = @ion_channel_flux;
channels{19}.ion = 3;
channels{19}.open = false;
channels{19}.num_states = 3;
channels{19}.init_states = [0; 1; 0];
channels{19}.rhs_states = @CaCh_kinetics;
channels{19}.open_func = @CaCh_open_probability;

% Bulk Calcium channels prejunctional cell (high)
channels{20}.lx = G.Lix - lx_length - dx_min;  % nm
channels{20}.ly = G.Liy;                       % nm
channels{20}.lz = G.Lm;                        % nm
channels{20}.coordinate = 'z';
channels{20}.direction = 'ie';
channels{20}.A = channels{20}.lx*channels{20}.ly;
channels{20}.channel_start_x = dx_min;
channels{20}.channel_start_y = G.Ley+G.Lm;
channels{20}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{20}.g = 8;       % pS
channels{20}.nc = 2000/2/4;
channels{20}.flux = @ion_channel_flux;
channels{20}.ion = 3;
channels{20}.open = false;
channels{20}.num_states = 3;
channels{20}.init_states = [0; 1; 0];
channels{20}.rhs_states = @CaCh_kinetics;
channels{20}.open_func = @CaCh_open_probability;

% Bulk Calcium channels postjunctional cell (upper)
channels{21}.lx = G.Lix - lx_length - dx_min;  % nm
channels{21}.ly = G.Lm;                        % nm
channels{21}.lz = G.Liz;                       % nm
channels{21}.coordinate = 'y';
channels{21}.direction = 'ie';
channels{21}.A = channels{21}.lx*channels{21}.lz;
channels{21}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{21}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{21}.channel_start_z = G.Lez+G.Lm;
channels{21}.g = 8;       % pS
channels{21}.nc = 2000/2/4;
channels{21}.flux = @ion_channel_flux;
channels{21}.ion = 3;
channels{21}.open = false;
channels{21}.num_states = 3;
channels{21}.init_states = [0; 1; 0];
channels{21}.rhs_states = @CaCh_kinetics;
channels{21}.open_func = @CaCh_open_probability;

% Bulk Calcium channels postjunctional cell (lower)
channels{22}.lx = G.Lix - lx_length - dx_min;  % nm
channels{22}.ly = G.Lm;                        % nm
channels{22}.lz = G.Liz;                       % nm
channels{22}.coordinate = 'y';
channels{22}.direction = 'ei';
channels{22}.A = channels{22}.lx*channels{22}.lz;
channels{22}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{22}.channel_start_y = G.Ley;
channels{22}.channel_start_z = G.Lez+G.Lm;
channels{22}.g = 8;       % pS
channels{22}.nc = 2000/2/4;
channels{22}.flux = @ion_channel_flux;
channels{22}.ion = 3;
channels{22}.open = false;
channels{22}.num_states = 3;
channels{22}.init_states = [0; 1; 0];
channels{22}.rhs_states = @CaCh_kinetics;
channels{22}.open_func = @CaCh_open_probability;

% Bulk Calcium channels postjunctional cell (low)
channels{23}.lx = G.Lix - lx_length - dx_min;  % nm
channels{23}.ly = G.Liy;                       % nm
channels{23}.lz = G.Lm;                        % nm
channels{23}.coordinate = 'z';
channels{23}.direction = 'ei';
channels{23}.A = channels{23}.lx*channels{23}.ly;
channels{23}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{23}.channel_start_y = G.Ley+G.Lm;
channels{23}.channel_start_z = G.Lez;
channels{23}.g = 8;       % pS
channels{23}.nc = 2000/2/4;
channels{23}.flux = @ion_channel_flux;
channels{23}.ion = 3;
channels{23}.open = false;
channels{23}.num_states = 3;
channels{23}.init_states = [0; 1; 0];
channels{23}.rhs_states = @CaCh_kinetics;
channels{23}.open_func = @CaCh_open_probability;

% Bulk Calcium channels postjunctional cell (high)
channels{24}.lx = G.Lix - lx_length - dx_min;  % nm
channels{24}.ly = G.Liy;                       % nm
channels{24}.lz = G.Lm;                        % nm
channels{24}.coordinate = 'z';
channels{24}.direction = 'ie';
channels{24}.A = channels{24}.lx*channels{24}.ly;
channels{24}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{24}.channel_start_y = G.Ley+G.Lm;
channels{24}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{24}.g = 8;       % pS
channels{24}.nc =  2000/2/4;
channels{24}.flux = @ion_channel_flux;
channels{24}.ion = 3;
channels{24}.open = false;
channels{24}.num_states = 3;
channels{24}.init_states = [0; 1; 0];
channels{24}.rhs_states = @CaCh_kinetics;
channels{24}.open_func = @CaCh_open_probability;

% Bulk to Potassium channels prejunctional cell (upper)
channels{25}.lx = G.Lix - lx_length - dx_min;  % nm
channels{25}.ly = G.Lm;                        % nm
channels{25}.lz = G.Liz;                       % nm
channels{25}.coordinate = 'y';
channels{25}.direction = 'ie';
channels{25}.A = channels{25}.lx*channels{25}.lz;
channels{25}.channel_start_x = dx_min;
channels{25}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{25}.channel_start_z = G.Lez+G.Lm;
channels{25}.g = 7.5;       % pS
channels{25}.nc = 1920/2/4;
channels{25}.flux = @ion_channel_flux;
channels{25}.ion = 2;
channels{25}.open = false;
channels{25}.num_states = 2;
channels{25}.init_states = [0; 1];
channels{25}.rhs_states = @toCh_kinetics;
channels{25}.open_func = @toCh_open_probability;

% Bulk to Potassium channels prejunctional cell (lower)
channels{26}.lx = G.Lix - lx_length - dx_min;  % nm
channels{26}.ly = G.Lm;                        % nm
channels{26}.lz = G.Liz;                       % nm
channels{26}.coordinate = 'y';
channels{26}.direction = 'ei';
channels{26}.A = channels{26}.lx*channels{26}.lz;
channels{26}.channel_start_x = dx_min;
channels{26}.channel_start_y = G.Ley;
channels{26}.channel_start_z = G.Lez+G.Lm;
channels{26}.g = 7.5;       % pS
channels{26}.nc = 1920/2/4;
channels{26}.flux = @ion_channel_flux;
channels{26}.ion = 2;
channels{26}.open = false;
channels{26}.num_states = 2;
channels{26}.init_states = [0; 1];
channels{26}.rhs_states = @toCh_kinetics;
channels{26}.open_func = @toCh_open_probability;

% Bulk to Potassium channels prejunctional cell (low)
channels{27}.lx = G.Lix - lx_length - dx_min;  % nm
channels{27}.ly = G.Liy;                       % nm
channels{27}.lz = G.Lm;                        % nm
channels{27}.coordinate = 'z';
channels{27}.direction = 'ei';
channels{27}.A = channels{27}.lx*channels{27}.ly;
channels{27}.channel_start_x = dx_min;
channels{27}.channel_start_y = G.Ley+G.Lm;
channels{27}.channel_start_z = G.Lez;
channels{27}.g = 7.5;       % pS
channels{27}.nc = 1920/2/4;
channels{27}.flux = @ion_channel_flux;
channels{27}.ion = 2;
channels{27}.open = false;
channels{27}.num_states = 2;
channels{27}.init_states = [0; 1];
channels{27}.rhs_states = @toCh_kinetics;
channels{27}.open_func = @toCh_open_probability;

% Bulk to Potassium channels prejunctional cell (high)
channels{28}.lx = G.Lix - lx_length - dx_min;  % nm
channels{28}.ly = G.Liy;                       % nm
channels{28}.lz = G.Lm;                        % nm
channels{28}.coordinate = 'z';
channels{28}.direction = 'ie';
channels{28}.A = channels{28}.lx*channels{28}.ly;
channels{28}.channel_start_x = dx_min;
channels{28}.channel_start_y = G.Ley+G.Lm;
channels{28}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{28}.g = 7.5;       % pS
channels{28}.nc = 1920/2/4;
channels{28}.flux = @ion_channel_flux;
channels{28}.ion = 2;
channels{28}.open = false;
channels{28}.num_states = 2;
channels{28}.init_states = [0; 1];
channels{28}.rhs_states = @toCh_kinetics;
channels{28}.open_func = @toCh_open_probability;

% Bulk to Potassium channels postjunctional cell (upper)
channels{29}.lx = G.Lix - lx_length - dx_min;  % nm
channels{29}.ly = G.Lm;                        % nm
channels{29}.lz = G.Liz;                       % nm
channels{29}.coordinate = 'y';
channels{29}.direction = 'ie';
channels{29}.A = channels{29}.lx*channels{29}.lz;
channels{29}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{29}.channel_start_y = G.Ley+G.Lm+G.Liy;
channels{29}.channel_start_z = G.Lez+G.Lm;
channels{29}.g = 7.5;       % pS
channels{29}.nc = 1920/2/4;
channels{29}.flux = @ion_channel_flux;
channels{29}.ion = 2;
channels{29}.open = false;
channels{29}.num_states = 2;
channels{29}.init_states = [0; 1];
channels{29}.rhs_states = @toCh_kinetics;
channels{29}.open_func = @toCh_open_probability;

% Bulk to Potassium channels postjunctional cell (lower)
channels{30}.lx = G.Lix - lx_length - dx_min;  % nm
channels{30}.ly = G.Lm;                        % nm
channels{30}.lz = G.Liz;                       % nm
channels{30}.coordinate = 'y';
channels{30}.direction = 'ei';
channels{30}.A = channels{30}.lx*channels{30}.lz;
channels{30}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{30}.channel_start_y = G.Ley;
channels{30}.channel_start_z = G.Lez+G.Lm;
channels{30}.g = 7.5;       % pS
channels{30}.nc = 1920/2/4;
channels{30}.flux = @ion_channel_flux;
channels{30}.ion = 2;
channels{30}.open = false;
channels{30}.num_states = 2;
channels{30}.init_states = [0; 1];
channels{30}.rhs_states = @toCh_kinetics;
channels{30}.open_func = @toCh_open_probability;

% Bulk to Potassium channels postjunctional cell (low)
channels{31}.lx = G.Lix - lx_length - dx_min;  % nm
channels{31}.ly = G.Liy;                       % nm
channels{31}.lz = G.Lm;                        % nm
channels{31}.coordinate = 'z';
channels{31}.direction = 'ei';
channels{31}.A = channels{31}.lx*channels{31}.ly;
channels{31}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{31}.channel_start_y = G.Ley+G.Lm;
channels{31}.channel_start_z = G.Lez;
channels{31}.g = 7.5;       % pS
channels{31}.nc = 1920/2/4;
channels{31}.flux = @ion_channel_flux;
channels{31}.ion = 2;
channels{31}.open = false;
channels{31}.num_states = 2;
channels{31}.init_states = [0; 1];
channels{31}.rhs_states = @toCh_kinetics;
channels{31}.open_func = @toCh_open_probability;

% Bulk to Potassium channels postjunctional cell (high)
channels{32}.lx = G.Lix - lx_length - dx_min;  % nm
channels{32}.ly = G.Liy;                       % nm
channels{32}.lz = G.Lm;                        % nm
channels{32}.coordinate = 'z';
channels{32}.direction = 'ie';
channels{32}.A = channels{32}.lx*channels{32}.ly;
channels{32}.channel_start_x = G.Lix + 2*G.Lm + G.L_cleft + lx_length;
channels{32}.channel_start_y = G.Ley+G.Lm;
channels{32}.channel_start_z = G.Lez+G.Lm+G.Liz;
channels{32}.g = 7.5;       % pS
channels{32}.nc =  1920/2/4;
channels{32}.flux = @ion_channel_flux;
channels{32}.ion = 2;
channels{32}.open = false;
channels{32}.num_states = 2;
channels{32}.init_states = [0; 1];
channels{32}.rhs_states = @toCh_kinetics;
channels{32}.open_func = @toCh_open_probability;

end
