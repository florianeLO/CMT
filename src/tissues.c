#include <stdio.h>
#include <math.h>

int main(void) {
    double surface_pressure_bar = 1.01325;
    double pressure_per_meter_bar = 0.1;
    double water_vapour_pressure_bar = 0.0627;
    double nitrogen_fraction = 0.7902;

    // Dive profile: points (time, depth) joined by straight lines
    double profile_time_min[6] = { 0.0, 1.5, 21.5, 24.0, 27.0, 27.5 };
    double profile_depth_m[6] = { 0.0, 30.0, 30.0, 5.0, 5.0, 0.0 };

    double total_time_min = 27.5;   // total dive time
    double time_step_min = 10.0 / 60.0;   // one step = 10 seconds, written in minutes
    int number_of_steps = 165;   // 27,5 minutes × 6 pas par minute = 165 pas

    // Half-lives of the 16 compartments of the ZH-L16C model
    double half_life_min[16] = { 5.0, 8.0, 12.5, 18.5, 27.0, 38.3, 54.3, 77.0,
        109.0, 146.0, 187.0, 239.0, 305.0, 390.0, 498.0, 635.0 };

    // Nitrogen pressure in each tissue: all start at the surface value
    double pressure_nitrogen_bar[16];
    for (int i = 0; i < 16; i++) {
        pressure_nitrogen_bar[i] = 0.75112;  }
    
    printf("Time: %f min \n", total_time_min);


    // Time loop: the dive is cut into small steps of time_step_min minutes
    for (int step = 0; step < number_of_steps; step++) {
        
        double current_time_min = step * time_step_min;  // Time at the start of this step

        // Find the interval of the profile that contains the current time
        int interval = 0;
        for (int k = 0; k < 5; k++) {
            if (current_time_min >= profile_time_min[k]) {
                interval = k;
            }
        }

        // Depth at the current time 
        double depth_m = profile_depth_m[interval]
            + (profile_depth_m[interval + 1] - profile_depth_m[interval]) / (profile_time_min[interval + 1] - profile_time_min[interval])
             * (current_time_min - profile_time_min[interval]);

        // Print the depth once per minute (every 6 steps) to check the profile
        if (step % 6 == 0) {
            printf("Time %.1f min: depth %.1f m\n", current_time_min, depth_m);
        }

        // Ambient pressure at the diver's depth
        double ambient_pressure_bar = surface_pressure_bar + pressure_per_meter_bar * depth_m;
        // Nitrogen pressure in the air the diver breathes
        double inspired_nitrogen_pressure_bar = nitrogen_fraction * (ambient_pressure_bar - water_vapour_pressure_bar);
        


        // Haldane equation, applied to each of the 16 tissues: nitrogen pressure in the tissue after time_min minutes at constant depth.
        for (int i = 0; i < 16; i++) {
            double rate_constant_per_min = log(2.0) / half_life_min[i];
            double new_pressure_nitrogen_bar = inspired_nitrogen_pressure_bar + (pressure_nitrogen_bar[i] - inspired_nitrogen_pressure_bar) * exp(-rate_constant_per_min * time_step_min);
            pressure_nitrogen_bar[i] = new_pressure_nitrogen_bar;
        }
    }
    // Final nitrogen pressure in each tissue
    for (int i = 0; i < 16; i++) {
        printf("Tissue %d: %f bar\n", i + 1, pressure_nitrogen_bar[i]);
    }


    return 0;
}