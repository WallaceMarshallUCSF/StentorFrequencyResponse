function [ result_matrix ] = simulate_frequency_response_heterogeneity_corners_only_v2(num_cells,min_frequency, frequency_multiplier, number_frequencies,  min_corner, scale_factor, scaling_exponent, histogram_sample)

% version 2 takes as input a frequency sample number, i.e. the tenth
% frequency sampled for histograms, and writes out htat histogram as
% numerical data

% modified veriosn in which all the cells have the same untrained response
% probability, but the corner frequencies are distibuted according to a
% pwoer law distribution to try and mimic the roll off.


% corners have a distribution with cdf given by ((f-min_corner)/scale_factor)^scaling exponent

% this gives a very close to -30 dB/decade roll off:  (scaling exponnet 2.5
% is almost as good, but 2.6 is just better).
% simulate_frequency_response_heterogeneity_corners_only(1000000, 0.0002, 1.1, 95,  -2.0, 0, 2.6)



% program to test idea that a heterogeneous population of cells, each
% having integral order frequency response, can generate a fractional order
% response at the level of the cell population.

% assumes a critically damped (Butterworth) two pole filter because we need
% the roll-off of individual cells to be steeper than 30 dB/decade

% then the idea is to have a scaling relation between the corner frequency
% and gain of each of the individual cells such that their corners all fall
% on a line with slope -30dB/decade.

% parameters

% frequency sweep:
% min frequency default 0.0002
% frequency_multiplier default 1.1
% number_frequencies default 100

% paramters relating to cell heterogeneity
% min_corner, max_corner - range of corner frequencies for cells in the
% population in units of log10 Hz.  assume a uniform distribution of log values
% scaling_exponent - expressed the ratio of the gain for a given corner frequency
% f2 relative to the gain at the minimum corner frequency f1 as f2/f2
% raised to some power.  default value is -3/2 based on our derivation.

% we assume that the gain for the minimum corner is just 1 
% doesnt' matter since it will all get normalized when making the bode plot

% example
% simulate_frequency_response_heterogeneity(100000, 0.0002, 1.1, 95,  -2.0, 0, -1.5)

% slight change in exponent gives a roll off of exacxtly 30
% simulate_frequency_response_heterogeneity(1000000, 0.0002, 1.1, 95,  -2.0, 0, -1.4)



frequency_samples = 0;

contraction_results = zeros(number_frequencies);
frequencies_tested = zeros(number_frequencies);

result_matrix = zeros(number_frequencies, 2);

histograms = zeros(10, number_frequencies);

for freq_counter = 1:number_frequencies
    frequency = (min_frequency) * frequency_multiplier^(freq_counter - 1);
    if (mod(freq_counter,10) == 0) 
        disp(['frequency ', num2str(frequency) ]);
    end
    frequencies_tested(freq_counter) = frequency; % for generating final plots
    

    
    num_contractions = 0;
    num_noncontractions = 0;
    contraction_probabilities_list = zeros(num_cells,1);
    for i = 1:num_cells
 
        min_corner_freq = 10^min_corner;  % convert from log to actual frequency
        
        corner_freq = min_corner_freq*(1-rand)^(-1/(scaling_exponent - 1));
        
        
        
        % corner_freq = 10^corner; % convert from log to actual frequency
        
        
        DC_gain = 1;  % in this model all cells have same dc gain just differnet corners
        
        %DC_gain = (corner_freq/min_corner_freq)^scaling_exponent;   % find the DC gain for the current cell
        
        contract_probability = DC_gain/sqrt( 1 + (frequency/corner_freq)^4);  % two-pole Butterworth filter amplitude response
        
        contraction_probabilities_list(i) = contract_probability;
        
        if (rand < contract_probability)
            num_contractions = num_contractions + 1;
        else
            num_noncontractions = num_noncontractions + 1;
        end
        
                                    
    end  % num_cells
    
    contraction_results(freq_counter) = num_contractions / (num_contractions + num_noncontractions);
    
   if (mod(freq_counter,10) == 0) 
       figure, 
        histogram(contraction_probabilities_list,20, 'BinLimits', [0, 1.0]);
        title(['frequency ',num2str(frequency),'     avg_contraction_prob ', num2str(contraction_results(freq_counter))]);
        frequency_samples = frequency_samples + 1;
        
        if frequency_samples == histogram_sample
            [counts, edges] = histcounts(contraction_probabilities_list, 20, 'BinLimits', [0, 1.0]);
            histogram_data = counts'/sum(counts)
        end
        
    end

     
end % freq_counter


max_contractions = max(contraction_results(:,1))

% generate Bode plot
gain_normalized_log_results = 20*log10(contraction_results/max_contractions);  % in dB
log_frequencies = log10(frequencies_tested);

result_matrix(:,1) = log_frequencies(:,1);
result_matrix(:,2) = gain_normalized_log_results(:,1);

figure;
plot(log_frequencies(:,1), gain_normalized_log_results(:,1), 'Color','b', 'LineWidth', 4 );


pnome = polyfit(    result_matrix((round(2*number_frequencies/3)):number_frequencies, 1), result_matrix((round(2*number_frequencies/3)):number_frequencies, 2), 1)
rolloff_slope = pnome(1)
intercept = pnome(2)
corner = -1*intercept/rolloff_slope





