#include <stdio.h> 

int main(void) {

    // Bubble model constants 
    double surface_tension = 0.05;   // surface tension of the tissue [N/m]
    double diffusion = 2e-9;        // nitrogen diffusion inside the tissue [m^2/s]
    double ostwald_solubility = 0.0165;      // nitrogen solubility inside the tissue 
    double initial_radius_m = 5e-6;          // radius of the initial bubble nucleus [m]

    // Time steps
    double line_step_s = 10.0;               // time between two lines of the file [s]
    int number_of_steps = 1000;          // each line step is cut into small steps
    double step_s = line_step_s / number_of_steps;   // = 0.01 s

    double radius_m = initial_radius_m;     // current bubble radius 


    FILE*tissue_file = fopen("results/tissues_output.csv", "r");

    if (tissue_file == NULL) {
        printf("Error");
        return 1;
    }

    char header_line[1000];
    fgets(header_line, sizeof header_line, tissue_file);

    double time_min;
    double depth_m;
    double ambient_pressure_bar;
    double tissue_pressure_bar[16];

    // output file  
    FILE *output_file = fopen("results/bubble_output.csv", "w");
    if (output_file == NULL) {
        printf("Error\n");
        return 1;
    }

    fprintf(output_file, "time_min,radius_um\n");  // first line of the output file: column names


    // Read one line per loop
    while (fscanf(tissue_file, "%lf,%lf,%lf", &time_min, &depth_m, &ambient_pressure_bar) == 3) {
        for (int i = 0; i < 16; i++) {
            fscanf(tissue_file, ",%lf", &tissue_pressure_bar[i]);
        }

        double ambient_pressure_Pa = ambient_pressure_bar * 100000;
        double tissue_pressure_Pa = tissue_pressure_bar[4] * 100000;
        
        fprintf(output_file,"%f,%f\n", time_min, radius_m * 1e6);   // write time and radius [µm] to the output file


        // The radius over the next 10 s  (Euler method)
        for (int k = 0; k < number_of_steps; k++) {
            // Pressure inside the bubble: ambient pressure + surface tension (Laplace)
            double bubble_pressure_pa = ambient_pressure_Pa + 2 * surface_tension / radius_m;

            // Rate of change of the radius : dR/dt in m/s using Epstein–Plesset model
            double radius_growth_rate = diffusion * ostwald_solubility * (tissue_pressure_Pa - bubble_pressure_pa) / (radius_m * bubble_pressure_pa);

            radius_m = radius_m + radius_growth_rate * step_s;

            // The nucleus never disappears: the radius stays at least the initial radius
            if (radius_m < initial_radius_m) {
                radius_m = initial_radius_m;
            }
        }
    }

    fclose(tissue_file);  
    fclose(output_file);

    return 0;
}