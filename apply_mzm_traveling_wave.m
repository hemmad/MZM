function E_out_complex = apply_mzm_traveling_wave(v_segments_uni, Fs, mzm_params, save_params)
% apply_mzm_traveling_wave
% Segmented multi-drive MZM model (Architecture B):
% - Each segment is independently driven.
% - Segment contributions are cascaded along the optical path.
% - Therefore, each segment's modulation must be time-aligned to the output
%   by the optical propagation delay from that segment to the output.

    [N_seg, N_samples] = size(v_segments_uni);

    % --- Parameter Setup & Defaults ---
    if ~isfield(mzm_params, 'c'), mzm_params.c = 299792458; end
    if ~isfield(mzm_params, 'n_opt'), mzm_params.n_opt = 2.2; end
    if ~isfield(mzm_params, 'n_rf'),  mzm_params.n_rf  = 2.4; end
    if ~isfield(mzm_params, 'rf_loss_db_per_cm_at_ghz'), mzm_params.rf_loss_db_per_cm_at_ghz = 0.5; end
    if ~isfield(mzm_params, 'rf_loss_ref_freq'),         mzm_params.rf_loss_ref_freq = 50e9; end
    if ~isfield(mzm_params, 'chirp_alpha'), mzm_params.chirp_alpha = 0; end
    if ~isfield(mzm_params, 'bias_phase'),  mzm_params.bias_phase  = pi/2; end
    if ~isfield(mzm_params, 'ER_lin')
        if isfield(mzm_params,'ER_dB'), mzm_params.ER_lin = 10^(mzm_params.ER_dB/10);
        else, mzm_params.ER_lin = 10; end
    end
    if ~isfield(mzm_params, 'target_Vpi'), error('mzm_params.target_Vpi is required.'); end
    if ~isfield(mzm_params, 'L_seg_lengths'), error('mzm_params.L_seg_lengths is required.'); end
    if ~isfield(mzm_params, 'pol_seg'), mzm_params.pol_seg = ones(1, N_seg); end

    % --- Enforce segment bookkeeping consistency ---
    L_vec = mzm_params.L_seg_lengths(:).';
    if numel(L_vec) ~= N_seg
        error('Size mismatch: v_segments_uni has %d segments but mzm_params.L_seg_lengths has %d.', ...
              N_seg, numel(L_vec));
    end
    L_total = sum(L_vec);  % Use sum for physical consistency
    if isfield(mzm_params, 'L_active') && abs(mzm_params.L_active - L_total) > 1e-15
        % Keep running; but use L_total for physics
        warning('mzm_params.L_active differs from sum(L_seg_lengths). Using sum(L_seg_lengths) = %.6g m.', L_total);
    end

    c = mzm_params.c;
    Vpi_total = mzm_params.target_Vpi;

    % --- FFT frequency axis (two-sided, FFT-ordered) ---
    if mod(N_samples, 2) == 0
        f_axis = [0:N_samples/2, -(N_samples/2 - 1):-1] * (Fs / N_samples);
    else
        f_axis = [0:(N_samples-1)/2, -((N_samples-1)/2):-1] * (Fs / N_samples);
    end

    % --- RF attenuation model alpha_rf(f) ---
    loss_db_per_m_ref = mzm_params.rf_loss_db_per_cm_at_ghz * 100; % dB/m at ref freq
    alpha_np_per_m_ref = loss_db_per_m_ref / (20 * log10(exp(1))); % Np/m at ref freq
    alpha_rf_f = zeros(size(f_axis));
    nz = (f_axis ~= 0);
    alpha_rf_f(nz) = alpha_np_per_m_ref * sqrt(abs(f_axis(nz)) / mzm_params.rf_loss_ref_freq);

    % --- Optical delay-to-output phasor per segment (Architecture B) ---
    z_start  = [0, cumsum(L_vec(1:end-1))];
    z_center = z_start + 0.5 * L_vec;
    tau_after = (mzm_params.n_opt * (L_total - z_center)) / c;  % seconds, 1xN_seg

    % opt_phasor: N_seg x N_samples
    opt_phasor = exp(-1j * 2*pi * (tau_after(:) * f_axis));

    % --- FFT of segment drives ---
    V_segments_freq = fft(v_segments_uni, [], 2);

    % --- Sum phase spectra with optical alignment ---
    total_phase_spectrum = zeros(1, N_samples);

    delta_beta_f = 2*pi * f_axis * (mzm_params.n_rf - mzm_params.n_opt) / c;
    delta_gamma_complex_f = alpha_rf_f + 1j * delta_beta_f; % 1xN_samples

    for k = 1:N_seg
        L_k = L_vec(k);
        V_drive_freq_k = V_segments_freq(k, :);

        % Effective Vpi for segment length L_k (constant Vpi*L assumption)
        Vpi_seg_k = Vpi_total * (L_total / L_k);

        % Segment E/O transfer H_eo_k(f) = (1 - exp(-Δγ L_k)) / (Δγ L_k)
        term = delta_gamma_complex_f * L_k;
        H_eo_k = ones(size(f_axis));
        idx = (abs(term) > 1e-12);
        H_eo_k(idx) = (1 - exp(-term(idx))) ./ term(idx);

        % Phase spectrum from segment k
        phase_spectrum_k = (pi * V_drive_freq_k / Vpi_seg_k) .* H_eo_k * mzm_params.pol_seg(k);

        % *** Critical for Architecture B: shift to output time reference ***
        phase_spectrum_k = phase_spectrum_k .* opt_phasor(k, :);

        total_phase_spectrum = total_phase_spectrum + phase_spectrum_k;
    end

    total_phase_diff_td = real(ifft(total_phase_spectrum));

    % --- Chirp/loss exponent (optional), also aligned to output ---
    total_induced_loss_exponent = zeros(1, N_samples);
    if mzm_params.chirp_alpha > 0
        V_offset = Vpi_total / 2;

        loss_total_spec = zeros(1, N_samples);
        for k = 1:N_seg
            L_k = L_vec(k);
            Vpi_seg_k = Vpi_total * (L_total / L_k);

            v_drive_eff_k = v_segments_uni(k, :) - V_offset;
            loss_k_td = mzm_params.chirp_alpha * (abs(v_drive_eff_k) / Vpi_seg_k);

            loss_k_spec = fft(loss_k_td);
            loss_k_spec = loss_k_spec .* opt_phasor(k, :); % align to output
            loss_total_spec = loss_total_spec + loss_k_spec;
        end
        total_induced_loss_exponent = real(ifft(loss_total_spec));
    end

    % --- MZM interference model ---
    phi_arm1 =  total_phase_diff_td / 2;
    phi_arm2 = -total_phase_diff_td / 2 + mzm_params.bias_phase;
    %phi_arm2 = -total_phase_diff_td / 2 - mzm_params.bias_phase;

    E_arm1 = exp(-total_induced_loss_exponent / 2) .* exp(1j * phi_arm1);
    E_arm2 = exp(-total_induced_loss_exponent / 2) .* exp(1j * phi_arm2);

    E_out_ideal_complex = 0.5 * (E_arm1 + E_arm2);

    % Apply finite extinction ratio (power remapping)
    ER_lin = mzm_params.ER_lin;
    T_ideal = abs(E_out_ideal_complex).^2;
    power_out_with_er = (T_ideal * (ER_lin - 1) + 1) / ER_lin;

    E_out_mag = sqrt(power_out_with_er);
    phase_out = angle(E_out_ideal_complex);
    E_out_complex = E_out_mag .* exp(1j * phase_out);

    % --- Optional data saving ---
    if nargin > 3 && ~isempty(save_params) && isstruct(save_params) && isfield(save_params, 'filename')
        fprintf('     >> Saving MZM I/O data to: %s\n', save_params.filename);
        input_data  = v_segments_uni;
        output_data = E_out_complex;
        save(save_params.filename, 'input_data', 'output_data', 'Fs', 'mzm_params');
    end
end
