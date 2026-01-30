function [filtered_signal, H, f] = supergaussian_lpf(Fs, bw, n, signal)
    % Fs: Sampling frequency (Hz)
    % bw: Bandwidth (Hz) at which power is attenuated by 3dB
    % n: Super-Gaussian order
    % signal: Input signal to be filtered

    % Number of samples
    N = length(signal);

    % Frequency vector
    df = Fs / N;
    if mod(N, 2) == 0
        f = (-N/2:N/2-1) * df; % Even length
    else
        f = (-(N-1)/2:(N-1)/2) * df; % Odd length
    end

    % Super-Gaussian transfer function
    %% BUG FIX: Corrected formula to match 3dB bandwidth definition.
    % The original formula H=exp(-(f/bw)^(2n)) corresponds to an attenuation of 1/e
    % at f=bw, not 1/sqrt(2) (i.e., -3dB). The corrected formula ensures that
    % |H(bw)|^2 = 0.5.
    H = exp(-log(sqrt(2)) * (abs(f) / bw).^(2 * n));

    % Apply filter in frequency domain
    signal_freq = fftshift(fft(signal));  % FFT with shift for symmetry
    filtered_signal_freq = signal_freq .* H;  % Multiply with filter response
    filtered_signal = ifft(ifftshift(filtered_signal_freq), 'symmetric');  % Inverse FFT to time domain
end