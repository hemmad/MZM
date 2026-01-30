function v_paths_out = apply_xtalk_cancellation(v_paths_in, cancellation_filters)
    % Applies crosstalk cancellation filtering to a set of signals.
    % This is a pre-compensation step done at the transmitter (TX DSP).
    %
    % v_paths_in:           Matrix [N_seg x N_samples] of ideal signals
    % cancellation_filters: Cell array of FIR filters from calculate_xtalk_cancellation_filters
    %
    % Returns the pre-distorted signals, ready for the physical channel.
    
    [N_seg, ~] = size(v_paths_in);
    
    % Start with the original signals
    v_paths_out = v_paths_in; 
    
    fprintf('   Applying crosstalk pre-compensation filtering...\n');
    
    % For each victim, subtract the filtered aggressor signals
    for k_vic = 1:N_seg
        
        cancellation_term = zeros(size(v_paths_in(1,:)));
        
        for j_agg = 1:N_seg
            if k_vic == j_agg, continue; end
            
            % Get the appropriate cancellation filter
            fir_filter = cancellation_filters{k_vic, j_agg};
            
            if isempty(fir_filter), continue; end
            
            % Get the aggressor signal
            aggressor_signal = v_paths_in(j_agg, :);
            
            % Convolve the aggressor with the filter to get the cancellation signal.
            % The filter is already negated, so we add the result.
            % 'same' ensures the output length matches the input.
            cancellation_signal_component = conv(aggressor_signal, fir_filter, 'same');
            
            cancellation_term = cancellation_term + cancellation_signal_component;
        end
        
        % Add the total cancellation term to the victim's ideal signal
        v_paths_out(k_vic, :) = v_paths_out(k_vic, :) + cancellation_term;
    end

end