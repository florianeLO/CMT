#include <stdio.h>
#include <math.h>

int main(void) {
    double surface_pressure_bar = 1.01325;
    double pressure_per_meter_bar = 0.1;
    double water_vapour_pressure_bar = 0.0627;
    double nitrogen_fraction = 0.7902;

    double depth_m = 30.0;
    double time_min = 5.0;

    // Half-lives of the 16 compartments of the ZH-L16C model
    double half_life_min[16] = { 5.0, 8.0, 12.5, 18.5, 27.0, 38.3, 54.3, 77.0,
        109.0, 146.0, 187.0, 239.0, 305.0, 390.0, 498.0, 635.0 };

    // Nitrogen pressure in each tissue: all start at the surface value
    double pressure_nitrogen_bar[16];
    for (int i = 0; i < 16; i++) {pressure_nitrogen_bar[i] = 0.75112;  }
    
    printf("Depth: %f m \n", depth_m);
    printf("Time: %f min \n", time_min);

    double ambient_pressure_bar = surface_pressure_bar + pressure_per_meter_bar * depth_m;
    // Ambient pressure at the diver's depth
    double inspired_nitrogen_pressure_bar = nitrogen_fraction * (ambient_pressure_bar - water_vapour_pressure_bar);
    // Nitrogen pressure in the air the diver breathes
    printf("Ambient pressure: %f bar\n", ambient_pressure_bar);   
    printf("Inspired nitrogen pressure: %f bar\n", inspired_nitrogen_pressure_bar); 

    // Haldane equation, applied to each of the 16 tissues: nitrogen pressure in the tissue after time_min minutes at constant depth.
    for (int i = 0; i < 16; i++) {
        double rate_constant_per_min = log(2.0) / half_life_min[i];
        double new_pressure_nitrogen_bar = inspired_nitrogen_pressure_bar + (pressure_nitrogen_bar[i] - inspired_nitrogen_pressure_bar) * exp(-rate_constant_per_min * time_min);
        printf("Tissue %d: %.5f bar\n", i + 1, new_pressure_nitrogen_bar);
    }
    
    return 0;
}