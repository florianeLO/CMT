/*
 * bubble.c - Growth and dissolution of a single spherical nitrogen bubble
 *            along a dive profile already computed by tissues.c.
 *
 * The bubble sits in the tissue that is the most supersaturated at each
 * instant (the leading compartment of the ZH-L16C model). Its radius follows
 * the quasi-stationary Epstein-Plesset equation for a diffusion-driven
 * bubble:
 *
 *     dR/dt = D * L * (P_tissue - P_bubble) / (R * P_bubble)
 *     P_bubble = P_ambient + 2 * sigma / R          (Laplace)
 *
 * The transient term of the full Epstein-Plesset solution, in
 * 1/sqrt(pi*D*t), is neglected: it matters only in the first instants after
 * nucleation, which are short compared with an ascent of several minutes.
 * The nucleus is assumed not to disappear, so the radius is never allowed to
 * fall below its initial value.
 *
 * Usage:
 *   bubble <tissues_output.csv> <output.csv> <summary.csv> [initial_radius_um]
 *
 * The output file holds the radius over time; the summary file holds the
 * indicators of the whole dive: the largest radius reached, when it happens,
 * and the radius at the moment the diver surfaces.
 *
 * The driving tension is read from the column p_leading_bar written by
 * tissues.c, so the bubble always follows the most supersaturated
 * compartment, which changes during the dive.
 *
 * Sources of the model and of the parameters:
 *   Epstein, P. S., Plesset, M. S. (1950). On the stability of gas bubbles in
 *     liquid-gas solutions. J. Chem. Phys. 18(11), 1505-1509.   (equation)
 *   Gernhardt, M. L. (1985). Tissue gas bubble dynamics during hypobaric
 *     exposures. SAE Technical Paper 851337.          (surface tension, radius)
 *   Van Liew, H. D., Burkard, M. E. (1993). Density of decompression bubbles
 *     and competition for gas among bubbles, tissue, and blood.
 *     J. Appl. Physiol. 75(5), 2293-2301.             (diffusion, solubility)
 */
#include <stdio.h>
#include <stdlib.h>

#define N_COMPARTMENTS 16
#define PA_PER_BAR 100000.0

/* Tissue properties for nitrogen (see the sources in the header) */
#define SURFACE_TENSION_N_PER_M   0.05     /* sigma, tissue-bubble interface */
#define DIFFUSION_M2_PER_S        2e-9     /* D, nitrogen in the tissue */
#define OSTWALD_SOLUBILITY        0.0165   /* L, nitrogen in the tissue */
#define DEFAULT_RADIUS_UM         5.0      /* R0, radius of the initial nucleus */

/* Integration: each line of the input file covers 10 s, cut into small steps */
#define LINE_STEP_S        10.0
#define SUBSTEPS_PER_LINE  1000            /* -> 0.01 s, stable for this equation */

/*
 * Radius after one sub-step of the Euler method [m].
 * Pressures in Pa, radius in m, step in s.
 */
static double update_radius(double radius_m, double tissue_pressure_pa,
                            double ambient_pressure_pa, double step_s,
                            double minimum_radius_m)
{
    /* Pressure inside the bubble: ambient pressure plus the Laplace term */
    double bubble_pressure_pa = ambient_pressure_pa
                              + 2.0 * SURFACE_TENSION_N_PER_M / radius_m;

    double growth_rate_m_per_s = DIFFUSION_M2_PER_S * OSTWALD_SOLUBILITY
                               * (tissue_pressure_pa - bubble_pressure_pa)
                               / (radius_m * bubble_pressure_pa);

    double new_radius_m = radius_m + growth_rate_m_per_s * step_s;

    /* The nucleus never disappears */
    if (new_radius_m < minimum_radius_m) {
        new_radius_m = minimum_radius_m;
    }
    return new_radius_m;
}

int main(int argc, char *argv[])
{
    if (argc != 4 && argc != 5) {
        fprintf(stderr,
                "Usage: %s <tissues_output.csv> <output.csv> <summary.csv> "
                "[initial_radius_um]\n", argv[0]);
        return 1;
    }
    const char *input_path = argv[1];
    const char *output_path = argv[2];
    const char *summary_path = argv[3];
    double initial_radius_um = (argc == 5) ? atof(argv[4]) : DEFAULT_RADIUS_UM;

    if (initial_radius_um <= 0.0) {
        fprintf(stderr, "Error: the initial radius must be positive\n");
        return 1;
    }
    double initial_radius_m = initial_radius_um * 1e-6;

    FILE *input_file = fopen(input_path, "r");
    if (input_file == NULL) {
        fprintf(stderr, "Error: cannot open %s\n", input_path);
        return 1;
    }
    FILE *output_file = fopen(output_path, "w");
    if (output_file == NULL) {
        fprintf(stderr, "Error: cannot write %s\n", output_path);
        fclose(input_file);
        return 1;
    }

    char header_line[2000];
    if (fgets(header_line, sizeof header_line, input_file) == NULL) {
        fprintf(stderr, "Error: %s is empty\n", input_path);
        fclose(input_file);
        fclose(output_file);
        return 1;
    }

    fprintf(output_file, "time_min,depth_m,radius_um,p_leading_bar,gf_max\n");

    double radius_m = initial_radius_m;
    double largest_radius_um = initial_radius_um;
    double time_of_largest_min = 0.0;
    double step_s = LINE_STEP_S / SUBSTEPS_PER_LINE;
    int number_of_lines = 0;

    /*
     * Radius at the moment the diver surfaces. Secondary indicator only: a
     * fast ascent leaves the bubble less time to grow before surfacing, so it
     * is biased by the duration of the ascent (see README).
     */
    double radius_at_surface_um = initial_radius_um;
    int has_been_deep = 0;         /* the diver has left the surface */
    int has_surfaced = 0;          /* and has come back to it */

    /* One line of the tissues file per loop */
    double time_min, depth_m, ambient_pressure_bar;
    while (fscanf(input_file, "%lf,%lf,%lf",
                  &time_min, &depth_m, &ambient_pressure_bar) == 3) {

        /* The 16 compartment pressures are not needed here, only skipped */
        double compartment_pressure_bar;
        for (int i = 0; i < N_COMPARTMENTS; i++) {
            if (fscanf(input_file, ",%lf", &compartment_pressure_bar) != 1) {
                fprintf(stderr, "Error: line %d of %s is incomplete\n",
                        number_of_lines + 2, input_path);
                fclose(input_file);
                fclose(output_file);
                return 1;
            }
        }

        /* Driving tension: the most supersaturated compartment at this instant */
        double leading_pressure_bar, gf_max, ceiling_m;
        int leading_compartment;
        if (fscanf(input_file, ",%lf,%lf,%d,%lf", &leading_pressure_bar, &gf_max,
                   &leading_compartment, &ceiling_m) != 4) {
            fprintf(stderr, "Error: line %d of %s has no indicator columns\n",
                    number_of_lines + 2, input_path);
            fclose(input_file);
            fclose(output_file);
            return 1;
        }
        number_of_lines++;

        fprintf(output_file, "%.6f,%.6f,%.6f,%.6f,%.6f\n",
                time_min, depth_m, radius_m * 1e6, leading_pressure_bar, gf_max);

        if (depth_m > 0.1) {
            has_been_deep = 1;
        } else if (has_been_deep && !has_surfaced) {
            radius_at_surface_um = radius_m * 1e6;
            has_surfaced = 1;
        }

        /* Radius over the 10 s that follow (Euler method) */
        double tissue_pressure_pa = leading_pressure_bar * PA_PER_BAR;
        double ambient_pressure_pa = ambient_pressure_bar * PA_PER_BAR;
        for (int k = 0; k < SUBSTEPS_PER_LINE; k++) {
            radius_m = update_radius(radius_m, tissue_pressure_pa,
                                     ambient_pressure_pa, step_s, initial_radius_m);
        }
        if (radius_m * 1e6 > largest_radius_um) {
            largest_radius_um = radius_m * 1e6;
            time_of_largest_min = time_min;
        }
    }

    fclose(input_file);
    fclose(output_file);

    if (number_of_lines == 0) {
        fprintf(stderr, "Error: no data line read in %s\n", input_path);
        return 1;
    }

    /* Indicators of the whole dive, in a one-line file read by the Python layer */
    FILE *summary_file = fopen(summary_path, "w");
    if (summary_file == NULL) {
        fprintf(stderr, "Error: cannot write the summary file %s\n", summary_path);
        return 1;
    }
    fprintf(summary_file,
            "initial_radius_um,radius_max_um,t_radius_max_min,radius_at_surface_um\n");
    fprintf(summary_file, "%.4f,%.4f,%.2f,%.4f\n", initial_radius_um,
            largest_radius_um, time_of_largest_min, radius_at_surface_um);
    fclose(summary_file);

    printf("bubble R0 %.2f um: %d lines, radius_max %.4f um at %.2f min\n",
           initial_radius_um, number_of_lines, largest_radius_um, time_of_largest_min);

    return 0;
}
