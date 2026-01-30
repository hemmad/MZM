function v_paths_out = apply_hybrid_xtalk_advanced3(v_paths_in, Fs, path_params)
% Applies an advanced hybrid crosstalk model:
% 1) Radiative/Substrate Crosstalk (FEXT-like)
% 2) Ground Bounce Crosstalk (resonant common impedance)
% 3) Near-End Crosstalk (NEXT) ~ k * dv/dt  (corrected: no normalization)

    [N_seg, N_samples] = size(v_paths_in);

    % --- Frequency vectors for FFT ---
    if mod(N_samples, 2) == 0
        f_onesided = (0:N_samples/2) * Fs / N_samples;
        len_onesided = N_samples/2 + 1;
    else
        f_onesided = (0:(N_samples-1)/2) * Fs / N_samples;
        len_onesided = (N_samples-1)/2 + 1;
    end
    w_rad_onesided = 2 * pi * f_onesided;

    if mod(N_samples, 2) == 0
        f_fft_ordered = [0:N_samples/2, -(N_samples/2 - 1):-1] * (Fs / N_samples);
    else
        f_fft_ordered = [0:(N_samples-1)/2, -((N_samples-1)/2):-1] * (Fs / N_samples);
    end
    w_fft_ordered = 2 * pi * f_fft_ordered;

    V_paths_in_freq = fft(v_paths_in, [], 2);

    % --- Component 1: Radiative/Substrate Crosstalk ---
    v_xtalk_radiative_time = zeros(N_seg, N_samples);
    if isfield(path_params, 'xtalk_rad_strength') && path_params.xtalk_rad_strength > 0
        fprintf('     Applying Radiative/Substrate Crosstalk...\n');
        V_xtalk_rad_total_freq = zeros(N_seg, N_samples);

        xtalk_rad_dc_coupling_matrix = zeros(N_seg);
        if N_seg > 1
            for r_vic = 1:N_seg
                for c_agg = 1:N_seg
                    if r_vic == c_agg, continue; end
                    dist = abs(r_vic - c_agg);
                    xtalk_rad_dc_coupling_matrix(r_vic, c_agg) = path_params.xtalk_rad_strength / (2^(dist-1));
                end
            end
        end

        rng_current_state_rad = rng;
        rng(path_params.xtalk_rad_phase_seed);
        random_phase_offset_matrix_rad = 2 * pi * rand(N_seg, N_seg);
        rng(rng_current_state_rad);

        for k_vic = 1:N_seg
            for j_agg = 1:N_seg
                if k_vic == j_agg, continue; end
                current_dc_coupling_rad = xtalk_rad_dc_coupling_matrix(k_vic, j_agg);
                if abs(current_dc_coupling_rad) < 1e-9, continue; end
                if ~isfield(path_params, 'delays_samples'), error('path_params.delays_samples is required.'); end
                S_nm_sec = (path_params.delays_samples(j_agg) - path_params.delays_samples(k_vic)) / Fs;

                x_inf_nm_sq = path_params.xtalk_rad_hf_amp_ratio^2;
                arg_sinc = w_rad_onesided * S_nm_sec / 2;

                sinc_term_vals = ones(size(arg_sinc));
                nz = abs(arg_sinc) > 1e-9;
                sinc_term_vals(nz) = sin(arg_sinc(nz)) ./ arg_sinc(nz);

                H_mag_profile_one_sided_sq = x_inf_nm_sq + (1 - x_inf_nm_sq) * sinc_term_vals.^2;
                H_mag_profile_one_sided_sq(H_mag_profile_one_sided_sq < 0) = 0;
                H_mag_profile_one_sided = sqrt(H_mag_profile_one_sided_sq);

                H_freq_mag_full_rad = zeros(1, N_samples);
                H_freq_mag_full_rad(1:len_onesided) = H_mag_profile_one_sided;
                if mod(N_samples, 2) == 0
                    H_freq_mag_full_rad(len_onesided+1 : N_samples) = H_mag_profile_one_sided(end-1:-1:2);
                else
                    H_freq_mag_full_rad(len_onesided+1 : N_samples) = H_mag_profile_one_sided(end:-1:2);
                end

                linear_phase_rad = w_fft_ordered * S_nm_sec / 2;
                random_phase_offset_rad = random_phase_offset_matrix_rad(k_vic, j_agg);
                total_phase_rad_freq = linear_phase_rad + random_phase_offset_rad;

                X_nm_rad_freq = current_dc_coupling_rad * H_freq_mag_full_rad .* exp(1j * total_phase_rad_freq);
                V_xtalk_rad_total_freq(k_vic,:) = V_xtalk_rad_total_freq(k_vic,:) + V_paths_in_freq(j_agg,:) .* X_nm_rad_freq;
            end
        end

        v_xtalk_radiative_time = real(ifft(V_xtalk_rad_total_freq, [], 2));
    end

    % --- Component 2: Ground Bounce Crosstalk ---
    v_xtalk_gb_time = zeros(N_seg, N_samples);
    if isfield(path_params, 'xtalk_gb_strength') && path_params.xtalk_gb_strength > 0 && path_params.xtalk_gb_resonance_freq_ghz > 0
        fprintf('     Applying Ground Bounce Crosstalk (Common-Source Model)...\n');

        omega0_gb = 2 * pi * path_params.xtalk_gb_resonance_freq_ghz * 1e9;
        Q_gb = path_params.xtalk_gb_quality_factor;

        s_gb = 1j * w_fft_ordered;
        numerator_gb   = (s_gb ./ (Q_gb * omega0_gb));
        denominator_gb = (s_gb./omega0_gb).^2 + (s_gb ./ (Q_gb * omega0_gb)) + 1;

        H_gb_base_freq = zeros(size(s_gb));
        valid = abs(denominator_gb) > 1e-12;
        H_gb_base_freq(valid) = numerator_gb(valid) ./ denominator_gb(valid);

        dc_idx = find(f_fft_ordered == 0, 1);
        if ~isempty(dc_idx), H_gb_base_freq(dc_idx) = 0; end

        H_gb_scaled_freq = path_params.xtalk_gb_strength * H_gb_base_freq;

        V_xtalk_gb_total_freq = zeros(N_seg, N_samples);
        for k_vic = 1:N_seg
            is_aggressor = true(1, N_seg);
            is_aggressor(k_vic) = false;

            V_aggressors_freq = sum(V_paths_in_freq(is_aggressor, :), 1);
            V_gb_noise_freq = V_aggressors_freq .* H_gb_scaled_freq;

            V_xtalk_gb_total_freq(k_vic,:) = V_gb_noise_freq;
        end

        v_xtalk_gb_time = real(ifft(V_xtalk_gb_total_freq, [], 2));
    end

    % --- Component 3: Near-End Crosstalk (NEXT) ---
    v_xtalk_next_time = zeros(N_seg, N_samples);
    if isfield(path_params, 'xtalk_next_strength') && path_params.xtalk_next_strength > 0
        fprintf('     Applying Near-End Crosstalk (NEXT)...\n');

        % Optional: coupling time constant (seconds). Default preserves order of magnitude
        % while restoring edge-rate dependence.
        if isfield(path_params, 'xtalk_next_tau_sec')
            tau_next_sec = path_params.xtalk_next_tau_sec;
        else
            tau_next_sec = 1/Fs;
        end

        for k_vic = 1:N_seg
            for j_agg = 1:N_seg
                if k_vic == j_agg, continue; end

                dist = abs(k_vic - j_agg);
                k_next = path_params.xtalk_next_strength / (2^(dist-1));
                if abs(k_next) < 1e-12, continue; end

                aggressor_signal = v_paths_in(j_agg, :);

                % dv/dt in V/s (first sample padded with 0)
                dvdt = [0, diff(aggressor_signal)] * Fs;

                % NEXT contribution in volts: k_next * tau_next * dv/dt
                next_contribution = k_next * tau_next_sec * dvdt;

                v_xtalk_next_time(k_vic, :) = v_xtalk_next_time(k_vic, :) + next_contribution;
            end
        end
    end

    % --- Combine ---
    v_paths_out = v_paths_in + v_xtalk_radiative_time + v_xtalk_gb_time + v_xtalk_next_time;
end
