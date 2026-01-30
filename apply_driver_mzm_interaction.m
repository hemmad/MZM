function v_out = apply_driver_mzm_interaction(v_in, Fs, amp_params, mzm_params)
    % Models the electrical interaction (impedance mismatch) between the
    % driver amplifier output and the MZM input.
    % This acts as a frequency-dependent filter on the drive signals.
    %
    % v_in:         Voltage signals from the physical path model [N_seg x N_samples]
    % Fs:           Sampling frequency (Hz)
    % amp_params:   Amplifier parameters, must contain .Z_out_ohm
    % mzm_params:   MZM parameters, must contain .Z_in_ohm and .C_in_pF
    %
    % Returns the voltage that is actually delivered to the MZM electrodes.

    fprintf('   Applying Driver-MZM electrical interface model (impedance mismatch)...\n');

    [~, N_samples] = size(v_in);

    % --- Parameter Defaults for Robustness ---
    if ~isfield(amp_params, 'Z_out_ohm'), amp_params.Z_out_ohm = 50; end
    if ~isfield(mzm_params, 'Z_in_ohm'), mzm_params.Z_in_ohm = 50; end
    if ~isfield(mzm_params, 'C_in_pF'), mzm_params.C_in_pF = 0.05; end % 50 fF is a typical value

    % --- Create Frequency Axis ---
    if mod(N_samples, 2) == 0
        f_axis = [0:N_samples/2, -(N_samples/2 - 1):-1] * (Fs / N_samples);
    else
        f_axis = [0:(N_samples-1)/2, -((N_samples-1)/2):-1] * (Fs / N_samples);
    end
    w_axis = 2 * pi * f_axis;

    % --- Define Impedances ---
    % Amplifier output impedance (assumed resistive for this model)
    Z_out = amp_params.Z_out_ohm;

    % MZM input impedance (modeled as a parallel Resistor-Capacitor)
    C_in = mzm_params.C_in_pF * 1e-12;
    Z_C = 1 ./ (1j * w_axis * C_in);
    Z_in_freq = (mzm_params.Z_in_ohm * Z_C) ./ (mzm_params.Z_in_ohm + Z_C);
    % Handle DC case where Z_C is Inf
    Z_in_freq(f_axis == 0) = mzm_params.Z_in_ohm;

    % --- Calculate Transfer Function H(f) = V_mzm / V_driver_source ---
    % This is a simple voltage divider: Z_in / (Z_in + Z_out)
    H_interaction = Z_in_freq ./ (Z_in_freq + Z_out);
    
    % --- Apply the filter to all input paths ---
    v_in_freq = fft(v_in, [], 2);
    v_out_freq = v_in_freq .* H_interaction;
    v_out = real(ifft(v_out_freq, [], 2));

end
