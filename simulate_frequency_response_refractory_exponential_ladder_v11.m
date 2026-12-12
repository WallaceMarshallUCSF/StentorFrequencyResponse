function [ result_matrix ] = simulate_frequency_response_refractory_exponential_ladder_v11(num_cells,num_iterations, timestep, min_frequency, frequency_multiplier, number_frequencies, input_magnitude,  decay_time, io_function_scale, io_function_midpoint, io_function_midpoint_refractory, io_function_max,      base_dvalue, base_gain,       dvalue_factor, gain_factor,   time_units, verbose)


% modified from v10 to have just 1 pole!

% modified from v8 to have 3 poles
%modified from v7 tohave 4 poles
% modified from v6 for special purpose of generating a plot with half as
% many poles (6 rather than 12)


% modified from v2 to fix the problem with units of the clock counter

% because the time is in arbitrary units in this simulation, added a
% time_unit parameter which is how many seconds of actual time corresponds
% to one unit of time in the simulation.  this only affects the
% log10freqency axis of the output, and is not used within the simulation
% itself.

% calls used to generate figure 5 F
%High force:
%simulate_frequency_response_refractory_exponential_ladder_v6(10,50000, 0.1,   0.0002, 1.1, 100,      10.0,    10.0,        0.6, 1.5, 20.0, 1.0,       0.005,	0.1,	1.65,	0.78,  10.0,   1)

%Low force:
%simulate_frequency_response_refractory_exponential_ladder_v6(100,50000, 0.1,   0.0002, 1.1, 100,      5.0,    10.0,        0.6, 1.5, 20.0, 1.0,       0.005,	0.1,	1.65,	0.78,  10.0,   1)



% simulate_frequency_response_refractory_exponential_ladder_v6(10,50000, 0.1,   0.0002, 1.1, 100,      10.0,    20.0,        0.6, 1.5, 20.0, 1.0,       0.005,	0.1,	1.65,	0.78,    1)


% simulate_frequency_response_refractory_exponential_ladder_v6(10,50000, 0.1,   0.0002, 1.1, 100,      10.0,    20.0,        0.6, 1.5, 20.0, 1.0,       0.005,	0.1,	1.65,	0.78,    1)

% these parameters do show that higher force gives a higher frequency
% corner.   however, they don't get a slope of -30 for the lower force, its more like -25.   



% modified from v1 to include the inhibitory ladder.

% simulate_frequency_response_refractory_exponential_ladder_v2(10,50000, 0.1,   0.0002, 1.1, 100,      1.0,    200.0,        0.6, 1.5, 20.0, 1.0,       0.005,	0.1,	1.65,	0.78,    1)

% default values for the ladder
%base_dvalue 0.005
%dvalue_factor 1.65
%base_gain 0.1
%gain_factor 0.78

% v1 just implements a refractory period as an exponential decay whose
% value affects the midpoint of the force-dependent io function, thereby
% allowing force to modulate the corner frequency.  the idea is that when a
% refradtory period fires, it makes it harder for a stimulus to drive a
% response, but with a sufficiently strong force the cell is still able to
% respond.  

% to comibne the exponential refracxtory period model with the camkII ladder model.
% use the ladder model from:
% simulate_frequency_response_multiple_parallel_v7(1,100000,	0.1,	0.0001,	1.09,	120,	1.0,	0.1,	0.002,	0.0,	0.005,	0.1,	1.0,	1.65,	1.65,	1.0,	0.78,	1)


% we assume that the refractory period acts by determining the midpoint of
% the force-dependent io function so that as the exponential decays, the
% midpoint shifts to make it easier and easier to trigger the response,
% until at infinite time, the midpoint is the same as the base value
% provided in the input parameter list.

% in addition, 
% we assume that the probability of a response triggering the next refractory period is given by the same
% force-dependent io model used in our receptor inactivation model

% i.e. p_response = io_function_max/(1 + exp(-1*io_function_scale*(input_magnitude - io_function_midpoint)) )

%default values for the io function:
%io_function_scale 0.6
%io_function_midpoint 1.5
%io_function_max 1

% default timestep 0.1


% so the procedure is that we simulate multiple cells, for each cell we
% have a timer for its refractory period.   each cell has its
% own camkII ladder, which gets activated directly by the input and NOT
% dependent on the state of the refractory period or timer, but which then
% gates the output to produce the overall response.  

% for the first version, lets assume that the ladder only affects whether
% or not the response leads to a visible contraction, but NOT whether or
% not the response triggers another refractory period.   this seems likke
% the simple assumption but we could try others in the future, it all
% depends where in the pathway the camkII ladder might feed in.  



% default value for decay time should be around the reciprocal corner
% frequency so around 200 sec.
% simulate_frequency_response_refractory_exponential_ladder_v1(10,50000, 0.0002, 1.1, 100,      1.0,    200.0,        0.6, 1.5, 20.0, 1.0, 1)

% yes this works:
%simulate_frequency_response_refractory_exponential_ladder_v1(10,50000, 0.0002, 1.1, 100,      10.0,    200.0,        0.6, 1.5, 20.0, 1.0, 1)





% modified from v2 to replace the constant refractory effect with an
% exponentially decaying effect that determines the probability of
% response.
% so after a contraction, the response probability abruptly shifts to
% p_response_refractory, and then decays back to p_response_normal with a
% time constant called decay_time.  the dcay time parameter replaces the
% "refractory_period" parameter from the previous versions.

% so the equation is p(t) = pn - (pn-pr)exp(-t/td)



% modified from v1 to replace the strictly fixed refractory period with a
% period drawn from a Gaussian distribtuion with a mean given by the
% refractory period parameter and a standard deviation given by the
% refractory_std parameter.

% example with a corner period of 500 and a smooth transition to roll-off
% simulate_frequency_response_refractory_model_v2(10,50000, 0.0002, 1.1, 100, 0.9, 0.0, 500.0, 200.0, 1)

% example showing how the curve hits a floor at high frequency when the contraction
% probability in the contraction probability is non-zero
% simulate_frequency_response_refractory_model_v2(10,50000, 0.0002, 1.1, 100, 0.9, 0.5, 500.0, 200.0, 1)

% program to simulate model for frequency response based on a fixed
% refratory period.

% we assume that stimuli are applied at some frequency, and then cells can
% contractx with probability p_response_normal. in the simplest version of the model, 
% this probability is 1. 

%  once a cell has
% contracted, it goes into a refractory state which responds with a
% probability p_response_refractory, presumably lower than
% p_response_normal and actually 0 in the simplest version of the model. 

% every time the cell contracts, its internal clock is reset to zero
% if the clock exceeds refractory period before contracting, the cell
% reverts to the normal sensitive condition.

% the simulation runs for a fixed number of stimuli given by num_iterations

% the simulation is run for several frequncies which are specified by
% giving a base frequency, a multiplier, and a number of frequencies to
% test.  for example we could start with 0.001 Hz and then do multiples of
% 10 that woudl give us 0.001Hz, 0.01 Hz, 0,1Hz, etc.

% num_cells  -   how many cells in the simulation
% num_iterations - how many stimuli to apply for each simulation
% min_frequency - base frequency
% frequency_multiplier - how much to multiply frequency for each new
% frequency
% number_frequencies - how many frequencies to test
% p_response_normal
% p_response_refractory
% refractory_period


% example with a refractory period matching the corner seen in the actual
% data and using a finer sampling of frequencies, which shows a step-like
% response near the corner which makes sense
% simulate_frequency_response_refractory_model_v1(10,10000, 0.0002, 1.1, 100, 0.9, 0.0, 500.0, 1)

% example with zero response probability during refractory period
% shows a flat passband, sharp corner, and linear roll-off
% simulate_frequency_response_refractory_model_v1(10,10000, 0.001, 2, 12, 0.9, 0.0, 60.0, 1)

% example with non-zero response probability during refractory period
% simulate_frequency_response_refractory_model_v1(10,10000, 0.001, 2, 12, 0.9, 0.1, 60.0, 1)
% results in a levelling off at very high freq


disp(['io_function_midpoint ', num2str(io_function_midpoint)]);
disp(['io_function_scale ', num2str(io_function_scale)]);
disp(['io_function_max ', num2str(io_function_max)]);

disp(['base_dvalue ', num2str(base_dvalue)]);
%base_dvalue = base_dvalue*60;
%disp(['base_dvalue in minutes ', num2str(base_dvalue)]);
disp(['dvalue_factor ', num2str(dvalue_factor)]);
disp(['base_gain ', num2str(base_gain)]);
disp(['gain_factor ', num2str(gain_factor)]);


dvalues = zeros(12);  % index 1 corresponds to n=0 etc
kvalues = zeros(12);
gain_values = zeros(12);
fraction_switch_values = zeros(12);

fraction_switch_base = 0.1;  % how much each species would normaly activate if we did not have a force-dependence
midpoint_base = io_function_midpoint; % for low frequency inhibitor species the io function uses the same midpoint as the receptor

for n=1:1
    
    
    
    
    
    dvalues(n) = base_dvalue*(dvalue_factor^(12*(n-1)) );
    %fraction_switch_values(n) = fraction_switch_base*(fraction_switch_factor^(n-1));
    fraction_switch_values(n) = fraction_switch_base;  % use a constnat fraction switch for all species
    

    
    gain_values(n) = base_gain*(gain_factor^(12*(n-1)));
    disp(['pole number ', num2str(n), '   frequency ', num2str(dvalues(n)),'   gain ', num2str(gain_values(n)),'  frac switch ', num2str(fraction_switch_values(n)) ]);
end


max_active_sum = 0;
for n=1:1
    max_active_sum = max_active_sum + gain_values(n);
    % this is the active sum (see below) if all species were fully populated in the q
    % state indicating that they are phosphorylated
end





contraction_results = zeros(number_frequencies);
frequencies_tested = zeros(number_frequencies);

result_matrix = zeros(number_frequencies, 2);

for freq_counter = 1:number_frequencies
    frequency = (min_frequency) * frequency_multiplier^(freq_counter - 1);
    if (mod(freq_counter,10) == 0) 
        disp(['frequency ', num2str(frequency) ]);
    end
    frequencies_tested(freq_counter) = frequency;
    
    steps_per_pulse = round(1/(timestep*frequency));
    
    num_contractions = 0;
    num_noncontractions = 0;
    for i = 1:num_cells
 
         % things to do when starting a new cell:
         % 1.  reset the ladder
         % 2.  reset the refractory timer clock
         
         % reset ladder
         p = zeros(1,1);  % reset state of kinase to have only the first state populated
         q = zeros(1,1);  % will store the populations of molecules in each of the states
         % note that the first state is when there is zero, so P0 has to be
         % represetned by p(1)
         for n=1:1
             p(n) = 100.0;
         end
        
        
        % reset clock_value that will store the time since the last contraction
        clock_value = 1000*decay_time/timestep;  % initailize to a high value
                                            % indicating the cell is not in
                                            % a refractory period
                                    
        for j=1:num_iterations
            
            % refractory clock determines the midpoint of the force io
            % curve
            % to simulate a refractory effect, we would want to shift the
            % midpoint to a very high value when the refractory period
            % starts and then have it decay back to the initial value.
            current_io_function_midpoint = io_function_midpoint - (io_function_midpoint - io_function_midpoint_refractory)*exp(-clock_value/(decay_time/timestep));
            
 
            
            % advance the clock that times refractory period
            %clock_value = clock_value + 1/frequency;
            clock_value = clock_value + 1;
            
            if (mod(j,steps_per_pulse) == 0) 
                
                
                active_sum = 0;
                inactive_sum = 0;
                
                for n=1:1
                    active_sum = active_sum + gain_values(n)*(q(n)/(p(n) + q(n)));  
                end
                
                
                           % with the updated midpoint, calculate the probability of
                % responding (i.e. the receptor going into a state that could
                % contract
                prob_responding = io_function_max/(1 + exp(-1*io_function_scale*(input_magnitude - current_io_function_midpoint)) );

                % for now, just use the refractory period and don't have the
                % ladder in place just to make sure the corner shifts with
                % force
                if rand <= prob_responding
                    % things to do when a cell responds to a  stimulus
                    
                    % check if it leads to a contraction or whther the
                    % ladder is blocking it
                    if rand <= (max_active_sum - active_sum)/max_active_sum
                        num_contractions = num_contractions + 1;
                    end
                    
                    
                    
                    % quick test to see what happens if ladder does not
                    % affect anything
                    %num_contractions = num_contractions + 1;
                    
                    
                    % reset the refractory clock 
                    % in this initial verison we reset the clock whether or
                    % not the actual contraction is blocked by the ladder
                    clock_value = 0;
                    
                else
                    num_noncontractions = num_noncontractions + 1;
                end
                
                
                % now calculate state changes for kinase subunits when a
                % stimulus arrives
                % this is done AFTER testing for the cell response, because
                % we assume it takes time for them to all switch so their
                % effect isn't seen until later
                for n=1:1
                    p(n) = p(n) - fraction_switch_values(n)*p(n);
                    q(n) = q(n) + fraction_switch_values(n)*p(n);
                end
                                                                
                
            end  % operations to do when an impulse arrives
          
            
            
            % dynamics of phosphorylated kinase subunits
            % which are continuously updated in between impulses
            deltap = zeros(1);
            deltaq = zeros(1);
            for n=1:1
                % note in this version kappa isn't used, we only have
                % spontaneous decay not spontaneous activation
                deltap(n) = -1*kvalues(n)*p(n) + dvalues(n)*q(n) ;
                deltaq(n) = kvalues(n)*p(n) - dvalues(n)*q(n);
            end
            
            for n=1:1
                p(n) = p(n) + deltap(n)*timestep;
                q(n) = q(n) + deltaq(n)*timestep;
                if p(n) < 0
                    p(n) = 0;
                end
                if q(n) < 0
                    q(n) = 0;
                end
                if p(n) > 100
                    p(n) = 100;
                    q(n) = 0;
                end
                if q(n) > 100
                    q(n) = 100;
                    p(n) = 0;
                end
            end
            
        end  % num_iterations
    end  % num_cells
    
    contraction_results(freq_counter) = num_contractions / (num_contractions + num_noncontractions);
     
end % freq_counter


max_contractions = max(contraction_results(:,1))

% generate Bode plot
gain_normalized_log_results = 20*log10(contraction_results/max_contractions);  % in dB
log_frequencies = log10(frequencies_tested/time_units);

result_matrix(:,1) = log_frequencies(:,1);
result_matrix(:,2) = gain_normalized_log_results(:,1);

if verbose == 1
    figure;
    plot(log_frequencies(:,1), gain_normalized_log_results(:,1), 'Color','b', 'LineWidth', 4 );
end

pnome = polyfit(    result_matrix((round(3*number_frequencies/4)):number_frequencies, 1), result_matrix((round(3*number_frequencies/4)):number_frequencies, 2), 1)
rolloff_slope = pnome(1)
intercept = pnome(2)
corner = -1*intercept/rolloff_slope


