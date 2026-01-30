function cancellation_filters = calculate_xtalk_cancellation_filters(path_params, amp_params, mzm_params, Fs, N_samples, N_seg, filter_len)
    % Calculates FIR filters for crosstalk pre-compensation.
    % This function "sounds" the channel by sending an impulse on each
    % aggressor path and measuring the response on the victim paths.
    %
    % MODIFIED to include the Driver-MZM interaction AND MZM E/O response.
    %
    % path_params:  Structure with physical path parameters for crosstalk model
    % amp_params:   Amplifier parameters (for Z_out)
    % mzm_params:   Structure with MZM parameters (for Z_in and H_eo)
    % Fs:           Sampling Frequency (Hz)
    % N_samples:    Total samples for the impulse response simulation
    % N_seg:        Number of parallel paths/segments
    % filter_len:   The desired length (number of taps) for the FIR filters

    fprintf('   Calculating crosstalk cancellation filters (Filter Taps = %d)...\n', filter_len);
    
    cancellation_filters = cell(N_seg, N_seg);
    
    impulse_delay = 2 * filter_len; 
    impulse_signal = zeros(1, N_samples);
    impulse_signal(impulse_delay) = 1;

    % Create a common frequency axis for all transfer functions
    if mod(N_samples, 2) == 0
        f_axis = [0:N_samples/2, -(N_samples/2 - 1):-1] * (Fs / N_samples);
    else
        f_axis = [0:(N_samples-1)/2, -((N_samples-1)/2):-1] * (Fs / N_samples);
    end

    % =================== NEW: CALCULATE DRIVER-MZM H_interaction =====================
    fprintf('     (Cancellation Calc) Including Driver-MZM interaction in channel model...\n');
    w_axis = 2 * pi * f_axis;
    % Use same defaults as the main function for consistency
    if ~isfield(amp_params, 'Z_out_ohm'), amp_params.Z_out_ohm = 50; end
    if ~isfield(mzm_params, 'Z_in_ohm'), mzm_params.Z_in_ohm = 50; end
    if ~isfield(mzm_params, 'C_in_pF'), mzm_params.C_in_pF = 0.05; end
    Z_out = amp_params.Z_out_ohm;
    C_in = mzm_params.C_in_pF * 1e-12;
    Z_C = 1 ./ (1j * w_axis * C_in);
    Z_in_freq = (mzm_params.Z_in_ohm * Z_C) ./ (mzm_params.Z_in_ohm + Z_C);
    Z_in_freq(f_axis == 0) = mzm_params.Z_in_ohm;
    H_interaction = Z_in_freq ./ (Z_in_freq + Z_out);
    % =================================================================================

    % =================== CALCULATE MZM H_eo =====================
    fprintf('     (Cancellation Calc) Including MZM E/O response in channel model...\n');
    H_eo = calculate_mzm_eo_response(f_axis, mzm_params, Fs);
    % ===================================================================

    % Combine all linear transfer functions that occur after the crosstalk
    H_total_downstream = H_interaction .* H_eo;

    for j_agg = 1:N_seg % Loop through each path as an aggressor
        v_impulse_in = zeros(N_seg, N_samples);
        v_impulse_in(j_agg, :) = impulse_signal;

        % Apply the physical crosstalk model to the impulse.
        v_paths_with_xtalk = apply_hybrid_xtalk_advanced3(v_impulse_in, Fs, path_params);
        
        % =================== APPLY ALL DOWNSTREAM FILTERS =================
        % The physical signal is filtered by the interaction THEN the MZM E/O response.
        v_paths_freq = fft(v_paths_with_xtalk, [], 2);
        v_paths_freq_filtered = v_paths_freq .* H_total_downstream; % Apply combined filter
        v_paths_out = real(ifft(v_paths_freq_filtered, [], 2));
        % =================================================================

        for k_vic = 1:N_seg % Loop through each path as a victim
            if k_vic == j_agg, continue; end
            
            xtalk_impulse_response = v_paths_out(k_vic, :);
            
            [~, peak_idx] = max(abs(xtalk_impulse_response));
            start_idx = max(1, peak_idx - floor(filter_len/2));
            end_idx = start_idx + filter_len - 1;
            
            if end_idx > N_samples
                end_idx = N_samples;
                start_idx = end_idx - filter_len + 1;
            end
            
            truncated_response = xtalk_impulse_response(start_idx:end_idx);
            cancellation_filters{k_vic, j_agg} = -truncated_response;
        end
    end
    fprintf('   ...cancellation filter calculation complete.\n');
end
