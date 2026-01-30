function params = define_mzm_params()
    params = struct();

    % --- Segment geometry (Architecture B expects ordered segments along z) ---
    params.L_seg_lengths = [0.3e-3, 0.3e-3, 0.3e-3, 0.3e-3];   % meters
    params.N_seg = numel(params.L_seg_lengths);        % derive (robust)

    % Optional: polarity/weight per segment (must match N_seg)
    params.pol_seg = ones(1, params.N_seg);

    % --- Electro-optic parameters (can be overridden in main) ---
    params.target_Vpi = 1.2;           % Vpi of TOTAL modulator length
    params.n_opt = 2.2;
    params.n_rf  = 2.4;
    params.c = 299792458;

    % --- Bias / extinction ratio ---
    params.ER_dB = 10;
    params.ER_lin = 10^(params.ER_dB / 10);
    params.bias_phase = pi/2;

    % --- Chirp / loss (optional) ---
    params.chirp_alpha = 0;

    % --- Total active length (always consistent with segments) ---
    params.L_active = sum(params.L_seg_lengths);

    % NOTE:
    % Do not compute/store params.Vpi_seg here. The corrected (B) MZM model
    % computes each segment's effective Vpi from target_Vpi and L_seg_lengths.
end
