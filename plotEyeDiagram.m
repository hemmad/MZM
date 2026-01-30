function plotEyeDiagram(signal, SpS, Tsym, titleStr, ylabelStr)
%plotEyeDiagram Plots an eye diagram with customizable title and ylabel.
%   MODIFIED to have white background, blue plot lines, and black axes.
%
%   plotEyeDiagram(signal, SpS, Tsym, titleStr, ylabelStr) 
%   generates an eye diagram of the input signal signal, 
%   with the x-axis representing time in picoseconds. SpS is the samples 
%   per symbol, Tsym is the symbol period in seconds, titleStr is the 
%   title of the plot, and ylabelStr is the label for the y-axis.
%
%   Inputs:
%       signal: The signal to plot.
%       SpS: Samples per symbol.
%       Tsym: Symbol period in seconds.
%       titleStr: The title of the eye diagram plot.
%       ylabelStr: The label for the y-axis.

    % Generate the basic eye diagram
    eyediagram(signal, 2 * SpS);

    % --- Apply Color Customizations ---
    fig = gcf; % Get current figure handle
    ax = gca;  % Get current axes handle

    % 1. Change Figure Background Color to White
    set(fig, 'Color', 'w');

    % 2. Change Axis Background Color to White
    set(ax, 'Color', 'w'); % Sets the area *inside* the axes

    % 3. Change Axis Lines, Ticks, and Tick Labels Color to Black
    set(ax, 'XColor', 'k', 'YColor', 'k'); 

    % 4. Change Plot Line Color to Blue
    % Find all line objects within the current axes plotted by eyediagram
    lines = findobj(ax, 'Type', 'line');
    if ~isempty(lines)
        set(lines, 'Color', 'b'); % Set color of all found lines to blue
    end
    % --- End Color Customizations ---

    % Set Y-axis limits based on signal range
    min_val = min(signal);
    max_val = max(signal);
    if min_val == max_val % Handle constant signal
        ylim([min_val-1, max_val+1]);
    else
        ylim([min_val, max_val]);
    end
    
    % Set Title and Labels (with black color for visibility on white bg)
    title(titleStr, 'Color', 'k');
    ylabel(ylabelStr, 'Color', 'k');
    xlabel('Time (ps)', 'Color', 'k'); % Set xlabel color here before modifying ticks

    % Convert x-axis to time in picoseconds
    current_xticks = get(ax, 'XTick');
    
    % The time duration of the plot is 2 symbol periods
    time_window_ps = 2 * Tsym * 1e12;
    
    % The ticks are normalized from 0 to 2*SpS. Convert to ps.
    new_tick_labels = (current_xticks / (2*SpS)) * time_window_ps;
    
    set(ax, 'XTickLabel', sprintf('%.1f\n', new_tick_labels));

end