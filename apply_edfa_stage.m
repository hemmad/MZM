function [power_out_mW, ase_power_mW] = apply_edfa_stage(power_in_mW, Fs, channel_params)
    % Apply EDFA gain and add ASE noise (simplified power model)
    
    % Apply Gain
    gain_linear = 10^(channel_params.edfa_gain_db / 10);
    power_amp_mW = power_in_mW * gain_linear;
    
    % Calculate ASE Noise Power
    h = 6.62607015e-34;           % Planck's constant (J*s)
    c = 299792458;                % Speed of light (m/s)
    lambda_m = channel_params.lambda_nm * 1e-9;
    center_frequency = c / lambda_m;
    NF_linear = 10^(channel_params.edfa_nf_db / 10);
    
    % ASE power spectral density (one polarization, W/Hz)
    % P_ASE_density_W_Hz = h * center_frequency * NF_linear * (gain_linear - 1) / 2;
    % Total ASE power in simulation bandwidth Fs (assuming both polarizations are captured)
    P_ASE_total_W = h * center_frequency * NF_linear * (gain_linear - 1) * Fs;
    ase_power_mW = P_ASE_total_W * 1000;
    
    %% BUG FIX: Corrected ASE noise addition for a power-domain model.
    % The original model incorrectly added a zero-mean noise process, which does not
    % increase the average power. A correct power-domain model adds the average
    % ASE power directly. Modeling the random nature of ASE requires either an
    % E-field model (leading to beat noise) or a chi-squared random variable for power.
    % Adding the average power is the standard and correct simplification.
    
    power_out_mW = power_amp_mW + ase_power_mW;
    power_out_mW(power_out_mW < 0) = 0; % Ensure power is non-negative
    
    return
end