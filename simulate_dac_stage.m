function [dac_out, dac_quantized, dac_info] = simulate_dac_stage(signal_in, Fs, dac_params)


    %% Input validation and defaults
    was_row = isrow(signal_in);
    signal_in = signal_in(:);  % Convert to column vector
    N = length(signal_in);
    
    if ~isfield(dac_params, 'v_min'), dac_params.v_min = 0; end
    if ~isfield(dac_params, 'v_max'), dac_params.v_max = 1; end
    
    dac_info = struct();
    
    %% Create frequency axis (column vector)
    df = Fs / N;
    if mod(N, 2) == 0
        f_axis = ((-N/2):(N/2-1))' * df;
    else
        f_axis = ((-(N-1)/2):((N-1)/2))' * df;
    end
    f_axis_positive = abs(f_axis);
    
    %% STEP 1: QUANTIZATION
    quantization_levels = 2^dac_params.bits;
    v_range = dac_params.v_max - dac_params.v_min;
    step_size = v_range / (quantization_levels - 1);
    
    signal_scaled_indices = (signal_in - dac_params.v_min) / v_range * (quantization_levels - 1);
    quantized_indices = round(signal_scaled_indices);
    quantized_indices = max(0, min(quantization_levels - 1, quantized_indices));
    dac_quantized = dac_params.v_min + quantized_indices * step_size;
    
    dac_info.quantization_snr_db = 6.02 * dac_params.bits + 1.76;
    
    %% STEP 2: BANDWIDTH LIMITATION
    if isfield(dac_params, 'bw') && dac_params.bw > 0 && dac_params.bw < Fs/2
        n_filter = 4;
        dac_bw_limited = supergaussian_lpf_internal(Fs, dac_params.bw, n_filter, dac_quantized);
    else
        dac_bw_limited = dac_quantized;
    end
    
    %% STEP 3: NOISE MODEL
    if isfield(dac_params, 'jitter_rms') && dac_params.jitter_rms > 0
        % ---- Frequency-dependent jitter noise ----
        sigma_t = dac_params.jitter_rms;
        
        P_quant = (step_size^2) / 12;
        P_signal = mean((dac_bw_limited - mean(dac_bw_limited)).^2);
        if P_signal == 0
            P_signal = (v_range/2)^2 / 2;
        end
        
        f_for_calc = max(f_axis_positive, df);
        P_jitter_vs_f = P_signal * (2 * pi * f_for_calc * sigma_t).^2;
        P_noise_total_vs_f = P_quant + P_jitter_vs_f;
        
        SNR_vs_f = 10 * log10(P_signal ./ P_noise_total_vs_f);
        ENOB_vs_f = (SNR_vs_f - 1.76) / 6.02;
        
        dac_info.enob_vs_freq = ENOB_vs_f(:)';
        dac_info.freq_axis = f_axis(:)';
        dac_info.jitter_snr_at_nyquist = -20*log10(2*pi*(Fs/2)*sigma_t);
        
        % Generate frequency-shaped noise
        quant_noise_psd = ones(N, 1) * P_quant;
        jitter_noise_psd = P_signal * (2 * pi * f_for_calc * sigma_t).^2;
        total_noise_psd = quant_noise_psd + jitter_noise_psd;
        
        white_noise_td = randn(N, 1);
        white_noise_fd = fftshift(fft(white_noise_td)) / sqrt(N);
        noise_shaping = sqrt(total_noise_psd);
        shaped_noise_fd = white_noise_fd .* noise_shaping;
        shaped_noise_td = real(ifft(ifftshift(shaped_noise_fd))) * sqrt(N);
        
        current_noise_power = mean(shaped_noise_td.^2);
        target_noise_power = mean(total_noise_psd);
        if current_noise_power > 0
            dac_noise = shaped_noise_td * sqrt(target_noise_power / current_noise_power);
        else
            dac_noise = zeros(N, 1);
        end
        
        dac_out = dac_bw_limited + dac_noise;
        dac_info.noise_model = 'frequency_dependent_jitter';
        dac_info.jitter_rms_fs = sigma_t * 1e15;
        
    elseif isfield(dac_params, 'snr_db') && dac_params.snr_db > 0
        % ---- Fallback: frequency-independent noise ----
        signal_power = mean((dac_bw_limited - mean(dac_bw_limited)).^2);
        snr_linear = 10^(dac_params.snr_db / 10);
        
        if signal_power > 0 && snr_linear > 0
            noise_power = signal_power / snr_linear;
            dac_noise = sqrt(noise_power) * randn(N, 1);
            dac_out = dac_bw_limited + dac_noise;
        else
            dac_out = dac_bw_limited;
        end
        
        enob_equivalent = (dac_params.snr_db - 1.76) / 6.02;
        dac_info.enob_vs_freq = ones(1, N) * enob_equivalent;
        dac_info.freq_axis = f_axis(:)';
        dac_info.noise_model = 'frequency_independent_snr';
    else
        dac_out = dac_bw_limited;
        dac_info.enob_vs_freq = ones(1, N) * dac_params.bits;
        dac_info.freq_axis = f_axis(:)';
        dac_info.noise_model = 'none';
    end
    
    %% Store diagnostic info
    dac_info.bits = dac_params.bits;
    dac_info.bandwidth_hz = dac_params.bw;
    dac_info.sample_rate_hz = Fs;
    dac_info.v_range = v_range;
    dac_info.lsb_voltage = step_size;
    
    %% Restore original orientation
    if was_row
        dac_out = dac_out(:)';
        dac_quantized = dac_quantized(:)';
    else
        dac_out = dac_out(:);
        dac_quantized = dac_quantized(:);
    end
end

%% Internal Super-Gaussian LPF
function filtered_signal = supergaussian_lpf_internal(Fs, bw, n, signal)
    was_row = isrow(signal);
    signal = signal(:);
    N = length(signal);
    df = Fs / N;
    
    if mod(N, 2) == 0
        f = ((-N/2):(N/2-1))' * df;
    else
        f = ((-(N-1)/2):((N-1)/2))' * df;
    end
    
    H = exp(-log(sqrt(2)) * (abs(f) / bw).^(2 * n));
    
    signal_freq = fftshift(fft(signal));
    filtered_signal = real(ifft(ifftshift(signal_freq .* H)));
    
    if was_row
        filtered_signal = filtered_signal(:)';
    end
end