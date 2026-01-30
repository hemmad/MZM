function pd_voltage = apply_photodetector_stage(power_in_mW, Fs, pd_params)
    % Simulate Photodetector: O/E, Noise, Bandwidth
    
    power_in_W = power_in_mW * 1e-3;
    
    % O/E Conversion
    photocurrent = power_in_W * pd_params.responsivity; % Amperes
    
    % Add Noise (if enabled)
    if pd_params.add_noise
        q = 1.60217663e-19;   % Electron charge (C)
        kB = 1.38064852e-23;  % Boltzmann constant (J/K)
        
        % Noise Bandwidth (limited by PD BW or Nyquist)
        noise_bandwidth = min(pd_params.bw, Fs/2);
        
        % Shot Noise (depends on average current)
        avg_photocurrent = mean(photocurrent);
        if avg_photocurrent < 0, avg_photocurrent = 0; end % Current can't be negative
        shot_noise_variance = 2 * q * avg_photocurrent * noise_bandwidth;
        shot_noise_std_dev = sqrt(shot_noise_variance);
        shot_noise = shot_noise_std_dev * randn(size(photocurrent));
        
        % Thermal Noise
        thermal_noise_variance = 4 * kB * pd_params.temp_k * noise_bandwidth / pd_params.R_load;
        thermal_noise_std_dev = sqrt(thermal_noise_variance);
        thermal_noise = thermal_noise_std_dev * randn(size(photocurrent));
        
        photocurrent_noisy = photocurrent + shot_noise + thermal_noise;
    else
        photocurrent_noisy = photocurrent;
    end
    
    % Apply PD Bandwidth Limit (Butterworth LPF)
    if pd_params.bw > 0 && pd_params.bw < Fs/2
        nyquist_freq = Fs / 2;
        Wn = pd_params.bw / nyquist_freq;
        filter_order = 2; % Typical PD roll-off order
        [b_pd, a_pd] = butter(filter_order, Wn);
        photocurrent_filtered = filter(b_pd, a_pd, photocurrent_noisy);
    else
        photocurrent_filtered = photocurrent_noisy; % No BW limit or BW > Nyquist
    end
    
    % Convert to Voltage
    pd_voltage = photocurrent_filtered * pd_params.R_load;
    
    return
end