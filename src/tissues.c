#include <stdio.h>
#include <math.h>

int main(void) {
    double surface_pressure_bar = 1.01325;
    double pressure_per_meter_bar = 0.1;
    double water_vapour_pressure_bar = 0.0627;
    double nitrogen_fraction = 0.7902;

    double depth_m = 30.0;
    double time_min = 5.0;
    double half_life_min = 5.0;
    double pressure_nitrogen_bar = 0.75112;
    
    printf("Depth: %f m \n", depth_m);
    printf("Time: %f min \n", time_min);
    printf("Half life: %f min \n", half_life_min);
    printf("Starting nitrogen pressure in the tissu: %f bar \n", pressure_nitrogen_bar);

    double ambient_pressure_bar = surface_pressure_bar + pressure_per_meter_bar * depth_m;
    // Ambient pressure at the diver's depth
    double inspired_nitrogen_pressure_bar = nitrogen_fraction * (ambient_pressure_bar - water_vapour_pressure_bar);
    // Nitrogen pressure in the air the diver breathes
    printf("Ambient pressure: %f bar\n", ambient_pressure_bar);   
    printf("Inspired nitrogen pressure: %f bar\n", inspired_nitrogen_pressure_bar); 

    // Haldane equation: nitrogen pressure in the tissue after time_min minutes at constant depth. 
    double rate_constant_per_min = log(2.0) / half_life_min;
    double new_pressure_nitrogen_bar = inspired_nitrogen_pressure_bar + (pressure_nitrogen_bar - inspired_nitrogen_pressure_bar) * exp(-rate_constant_per_min * time_min);
    printf("New nitrogen pressure in the tissue: %f bar\n", new_pressure_nitrogen_bar);

    return 0;
}