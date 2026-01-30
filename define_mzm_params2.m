% --- START OF FILE define_mzm_params.m ---
function params = define_mzm_params2()
    params = struct();

    % --- Segment geometry (Architecture B expects ordered segments along z) ---
    % Increased length to 5mm total to create realistic bandwidth limitation
    params.L_seg_lengths = [1.25e-3, 1.25e-3, 1.25e-3, 1.25e-3];   % meters
    params.N_seg = numel(params.L_seg_lengths);

    % Optional: polarity/weight per segment (must match N_seg)
    params.pol_seg = ones(1, params.N_seg);

    % --- Electro-optic parameters ---
    params.target_Vpi = 4.0;           % Lower Vpi for longer device
    params.n_opt = 2.15;
    params.n_rf  = 2.35;               % Increased mismatch (delta n = 0.2)
    params.c = 299792458;

    % --- Bias / extinction ratio ---
    params.ER_dB = 25;                 % Better ER for PAM4
    params.ER_lin = 10^(params.ER_dB / 10);
    params.bias_phase = pi/2;

    % --- Chirp / loss (optional) ---
    params.chirp_alpha = 0;

    % --- Total active length ---
    params.L_active = sum(params.L_seg_lengths);
end