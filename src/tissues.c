#include <stdio.h>
#include <math.h>

int main(void) { 
    double surface_pressure_bar = 1.01325;
    double pressure_per_meter_bar = 0.1;
    double water_vapour_pressure_bar = 0.0627;
    double nitrogen_fraction = 0.7902;

    // Dive profile, read from the data file: points (time, depth) joined by straight lines
    double profile_time_min[100];
    double profile_depth_m[100];    // 100 = maximum number of points
    int number_of_points = 0;   // counts the points read so far (0 before reading the file)

    FILE *profile_file = fopen("data/profile_example.csv", "r");
    if (profile_file == NULL) {
        printf("Error: cannot open data/profile_example.csv\n");
        return 1;
    }

    char profile_header_line[200];
    fgets(profile_header_line, 200, profile_file);   // skip the first line  

    // Read one point per line until the end of the file 
    while (number_of_points < 100 && fscanf(profile_file, "%lf,%lf", &profile_time_min[number_of_points], &profile_depth_m[number_of_points]) == 2) {
        number_of_points = number_of_points + 1;
    }
    fclose(profile_file);

    double total_time_min = profile_time_min[number_of_points - 1];   // total dive time = time of the last point
    double time_step_min = 10.0 / 60.0;   // one step = 10 sec = 10/60 min
    int number_of_steps = total_time_min / time_step_min + 0.5;  // + 0.5 rounds to the nearest whole number
    printf("Time: %f min \n", total_time_min);

    // Coefficients of the 16 compartments of the ZH-L16C model, read from the data file
    int compartment[16];
    double half_life_min[16];
    double coefficient_a_bar[16];
    double coefficient_b[16];

    FILE *coefficient_file = fopen("data/zhl16c_n2.csv", "r");
    if (coefficient_file == NULL) {
        printf("Error: cannot open data/zhl16c_n2.csv\n");
        return 1;
    }

    char header_line[200];
    fgets(header_line, 200, coefficient_file);   

    for (int i = 0; i < 16; i++) {
        fscanf(coefficient_file, "%d,%lf,%lf,%lf",
            &compartment[i], &half_life_min[i], &coefficient_a_bar[i], &coefficient_b[i]);
    }
    fclose(coefficient_file);


    // Nitrogen pressure in each tissue: all start at the surface value
    double pressure_nitrogen_bar[16];
    for (int i = 0; i < 16; i++) {
        pressure_nitrogen_bar[i] = 0.75112;  
    }

    double max_gradient_percent[16];  // Highest percentage of the limit reached by each tissue during the dive
    for (int i = 0; i < 16; i++) {
        max_gradient_percent[i] = 0;  
    }


    FILE *output_file = fopen("results/tissues_output.csv", "w");
    if (output_file == NULL) {
        printf("Error: cannot open results/tissues_output.csv\n");
        return 1;
    }

    // First line of the output file: column names
    fprintf(output_file, "time_min,depth_m,ambient_pressure_bar");
    for (int i = 0; i < 16; i++) {
        fprintf(output_file, ",tissue_%d", i + 1);
    }
    fprintf(output_file, "\n");


    // Time loop: the dive is cut into small steps of time_step_min minutes
    for (int step = 0; step < number_of_steps; step++) {
        
        double current_time_min = step * time_step_min;  // Time at the start of this step

        // Find the interval of the profile that contains the current time
        int interval = 0;
        for (int k = 0; k < number_of_points - 1; k++) {
            if (current_time_min + 1e-9 >= profile_time_min[k]) {   // The margin (1e-9) avoids rounding errors
                interval = k;
            }
        }

        // Depth at the current time 
        double depth_m = profile_depth_m[interval]
            + (profile_depth_m[interval + 1] - profile_depth_m[interval]) / (profile_time_min[interval + 1] - profile_time_min[interval])
             * (current_time_min - profile_time_min[interval]);


        // Ambient pressure at the diver's depth
        double ambient_pressure_bar = surface_pressure_bar + pressure_per_meter_bar * depth_m;
        // Nitrogen pressure in the air the diver breathes
        double inspired_nitrogen_pressure_bar = nitrogen_fraction * (ambient_pressure_bar - water_vapour_pressure_bar);
        
        // Speed of the diver in this interval [m/min]
        double depth_rate_m_per_min = (profile_depth_m[interval + 1] - profile_depth_m[interval])
            / (profile_time_min[interval + 1] - profile_time_min[interval]);
        // How fast the inspired nitrogen pressure changes [bar/min]
        double inspired_rate_bar_per_min = nitrogen_fraction * pressure_per_meter_bar * depth_rate_m_per_min;
        

        // Start of a line in the output file: time, depth, ambient pressure
        fprintf(output_file, "%f,%f,%f", current_time_min, depth_m, ambient_pressure_bar);
        

        // For each of the 16 tissues: nitrogen pressure after one time step
        for (int i = 0; i < 16; i++) {
            
            fprintf(output_file, ",%f", pressure_nitrogen_bar[i]);   // nitrogen pressure of this tissue
            
            double m_value_bar = coefficient_a_bar[i] + ambient_pressure_bar / coefficient_b[i];  // Max nitrogen pressure this tissue tolerates at the current depth 
            double supersaturation_bar = pressure_nitrogen_bar[i] - ambient_pressure_bar;  // How much the tissue pressure exceeds the ambient pressure (negative = no risk)
            double gradient_percent = 100 * supersaturation_bar / (m_value_bar - ambient_pressure_bar);
            
            if (gradient_percent > max_gradient_percent[i]){
                max_gradient_percent[i] = gradient_percent;
            }

            double rate_constant_per_min = log(2.0) / half_life_min[i];  // Speed of gas exchange of this tissue, from its half-life
            double new_pressure_nitrogen_bar;  // Nitrogen pressure in the tissue at the end of the step
            
            if (depth_rate_m_per_min == 0.0) {
                // Constant depth: Haldane equation. The tissue moves towards the inspired nitrogen pressure.
                new_pressure_nitrogen_bar = inspired_nitrogen_pressure_bar
                    + (pressure_nitrogen_bar[i] - inspired_nitrogen_pressure_bar)
                    * exp(-rate_constant_per_min * time_step_min);
            } else {
                // Changing depth (descent or ascent): Schreiner equation. Same idea, but the inspired pressure changes during the step.
                new_pressure_nitrogen_bar = inspired_nitrogen_pressure_bar
                    + inspired_rate_bar_per_min * (time_step_min - 1.0 / rate_constant_per_min)
                    - (inspired_nitrogen_pressure_bar - pressure_nitrogen_bar[i] - inspired_rate_bar_per_min / rate_constant_per_min)
                    * exp(-rate_constant_per_min * time_step_min);
            }

            pressure_nitrogen_bar[i] = new_pressure_nitrogen_bar;   
        }
        fprintf(output_file, "\n");   // end of the line
    }

    fclose(output_file);
    
    // Final nitrogen pressure in each tissue
    for (int i = 0; i < 16; i++) {
        printf("Tissue %d: %f bar, max %.1f %%\n", i + 1, pressure_nitrogen_bar[i], max_gradient_percent[i]);
    }


    return 0;
}