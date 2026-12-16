/*
 * tissues.c - Nitrogen uptake and elimination in the 16 compartments of the
 *             Buhlmann ZH-L16C model, for one dive profile.
 *
 * The dive profile is a list of waypoints (time, depth) joined by straight
 * lines. On each segment the ambient pressure changes linearly, so the
 * compartment equations have an exact solution:
 *   - constant depth   -> Haldane equation
 *   - changing depth   -> Schreiner equation
 *
 * For every time step the program also computes, for the 16 compartments:
 *   - the M-value (maximum tolerated nitrogen pressure at the current depth)
 *   - the gradient factor gf = supersaturation / tolerated supersaturation
 *     (gf = 1 means the M-value of a compartment is exactly reached)
 *   - the leading compartment, i.e. the one with the highest gf
 *   - the ceiling, i.e. the shallowest depth the diver could ascend to
 *
 * Usage:
 *   tissues <profile.csv> <coefficients.csv> <output.csv> <summary.csv>
 *
 * The output file holds the full time series; the summary file holds the few
 * numbers that describe the whole dive (worst supersaturation, when and where
 * it happens, which compartment leads, highest ceiling, time spent
 * supersaturated), so the Python layer never has to recompute them.
 *
 * Sources of the model and of the coefficients:
 *   Buhlmann, A. A., Vollm, E. B., Nussberger, P. (2002). Tauchmedizin,
 *     5th ed. Springer, Berlin.                      (compartments, a and b)
 *   Schreiner, H. R., Kelley, P. L. (1971). A pragmatic view of
 *     decompression. In: Underwater Physiology IV, Academic Press, 205-219.
 *                                                    (linear-pressure solution)
 *   Baker, E. C. (1998). Understanding M-values.      (M-value, gradient factor)
 *
 * The equations and the C constructs were explained and debugged with the help
 * of Claude AI (see README, section Acknowledgments).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define N_COMPARTMENTS 16
#define MAX_PROFILE_POINTS 256

/* Physical constants (identical in the Python layer, see src/constants.py) */
#define SURFACE_PRESSURE_BAR   1.01325   /* atmospheric pressure at sea level */
#define BAR_PER_METER          0.1       /* pressure added by 1 m of sea water */
#define WATER_VAPOUR_BAR       0.0627    /* water vapour pressure in the lungs */
#define NITROGEN_FRACTION      0.7902    /* nitrogen fraction of dry air */
#define TIME_STEP_MIN          (10.0 / 60.0)   /* one time step = 10 seconds */

/* One dive profile: points (time, depth) joined by straight lines */
struct profile {
    double time_min[MAX_PROFILE_POINTS];
    double depth_m[MAX_PROFILE_POINTS];
    int number_of_points;
};

/* The ZH-L16C coefficients of the 16 compartments */
struct coefficients {
    double half_life_min[N_COMPARTMENTS];
    double a_bar[N_COMPARTMENTS];
    double b[N_COMPARTMENTS];
};

/* ------------------------------------------------------------------ */
/* Reading of the input files                                          */
/* ------------------------------------------------------------------ */

/* Reads the dive profile. Returns the number of points read, or -1 on error. */
static int read_profile(const char *path, struct profile *p)
{
    FILE *file = fopen(path, "r");
    if (file == NULL) {
        fprintf(stderr, "Error: cannot open the profile file %s\n", path);
        return -1;
    }

    char header_line[200];
    if (fgets(header_line, sizeof header_line, file) == NULL) {   /* skip the column names */
        fprintf(stderr, "Error: the profile file %s is empty\n", path);
        fclose(file);
        return -1;
    }

    p->number_of_points = 0;
    while (p->number_of_points < MAX_PROFILE_POINTS
           && fscanf(file, "%lf,%lf", &p->time_min[p->number_of_points],
                                      &p->depth_m[p->number_of_points]) == 2) {
        p->number_of_points++;
    }
    fclose(file);

    if (p->number_of_points < 2) {
        fprintf(stderr, "Error: %s contains %d point(s), at least 2 are needed\n",
                path, p->number_of_points);
        return -1;
    }
    return p->number_of_points;
}

/* Reads the 16 compartments. Returns 0 on success, -1 on error. */
static int read_coefficients(const char *path, struct coefficients *c)
{
    FILE *file = fopen(path, "r");
    if (file == NULL) {
        fprintf(stderr, "Error: cannot open the coefficient file %s\n", path);
        return -1;
    }

    char header_line[200];
    if (fgets(header_line, sizeof header_line, file) == NULL) {
        fprintf(stderr, "Error: the coefficient file %s is empty\n", path);
        fclose(file);
        return -1;
    }

    for (int i = 0; i < N_COMPARTMENTS; i++) {
        int compartment_number;
        if (fscanf(file, "%d,%lf,%lf,%lf", &compartment_number,
                   &c->half_life_min[i], &c->a_bar[i], &c->b[i]) != 4) {
            fprintf(stderr, "Error: %s stops at compartment %d, %d are needed\n",
                    path, i, N_COMPARTMENTS);
            fclose(file);
            return -1;
        }
    }
    fclose(file);
    return 0;
}

/* ------------------------------------------------------------------ */
/* The dive profile                                                    */
/* ------------------------------------------------------------------ */

/* Index of the profile segment that contains the given time. */
static int segment_at(const struct profile *p, double time_min)
{
    int segment = 0;
    for (int k = 0; k < p->number_of_points - 1; k++) {
        if (time_min + 1e-9 >= p->time_min[k]) {   /* the margin absorbs rounding errors */
            segment = k;
        }
    }
    return segment;
}

/* Speed of the diver on a segment [m/min]; positive = going down. */
static double depth_rate(const struct profile *p, int segment)
{
    return (p->depth_m[segment + 1] - p->depth_m[segment])
         / (p->time_min[segment + 1] - p->time_min[segment]);
}

/* Depth at a given time, by linear interpolation inside the segment. */
static double depth_at(const struct profile *p, int segment, double time_min)
{
    return p->depth_m[segment]
         + depth_rate(p, segment) * (time_min - p->time_min[segment]);
}

/* ------------------------------------------------------------------ */
/* The compartment model                                               */
/* ------------------------------------------------------------------ */

/* Nitrogen pressure in the air the diver breathes, at a given ambient pressure. */
static double inspired_nitrogen(double ambient_pressure_bar)
{
    return NITROGEN_FRACTION * (ambient_pressure_bar - WATER_VAPOUR_BAR);
}

/*
 * Nitrogen pressure in one compartment after one time step.
 *
 * inspired_rate is the speed at which the inspired nitrogen pressure changes
 * [bar/min]. When it is zero the Schreiner equation reduces to the Haldane
 * equation, but the two cases are kept apart to make the code easier to read.
 */
static double update_compartment(double pressure_bar, double inspired_bar,
                                 double inspired_rate_bar_per_min,
                                 double half_life_min, double step_min)
{
    double k = log(2.0) / half_life_min;    /* speed of gas exchange [1/min] */

    if (inspired_rate_bar_per_min == 0.0) {
        /* Constant depth: the compartment moves towards the inspired pressure */
        return inspired_bar + (pressure_bar - inspired_bar) * exp(-k * step_min);
    }
    /* Descent or ascent: the inspired pressure itself changes during the step */
    return inspired_bar
         + inspired_rate_bar_per_min * (step_min - 1.0 / k)
         - (inspired_bar - pressure_bar - inspired_rate_bar_per_min / k)
           * exp(-k * step_min);
}

/*
 * M-value of a compartment: the highest nitrogen pressure it tolerates at a
 * given ambient pressure (Buhlmann 2002, written as in Baker 1998).
 */
static double m_value(const struct coefficients *c, int i, double ambient_pressure_bar)
{
    return c->a_bar[i] + ambient_pressure_bar / c->b[i];
}

/*
 * Lowest ambient pressure a compartment tolerates [bar]: the inverse of the
 * M-value. Ascending above it would cross the limit of that compartment.
 */
static double tolerated_ambient(const struct coefficients *c, int i, double pressure_bar)
{
    return (pressure_bar - c->a_bar[i]) * c->b[i];
}

/* ------------------------------------------------------------------ */
int main(int argc, char *argv[])
{
    if (argc != 5) {
        fprintf(stderr,
                "Usage: %s <profile.csv> <coefficients.csv> <output.csv> <summary.csv>\n",
                argv[0]);
        return 1;
    }
    const char *profile_path = argv[1];
    const char *coefficient_path = argv[2];
    const char *output_path = argv[3];
    const char *summary_path = argv[4];

    struct profile dive;
    if (read_profile(profile_path, &dive) < 0) {
        return 1;
    }
    struct coefficients zhl16c;
    if (read_coefficients(coefficient_path, &zhl16c) < 0) {
        return 1;
    }

    double total_time_min = dive.time_min[dive.number_of_points - 1];
    int number_of_steps = (int)(total_time_min / TIME_STEP_MIN + 0.5);  /* nearest whole step */

    /* All compartments start at the nitrogen pressure of a diver at the surface */
    double pressure_bar[N_COMPARTMENTS];
    for (int i = 0; i < N_COMPARTMENTS; i++) {
        pressure_bar[i] = inspired_nitrogen(SURFACE_PRESSURE_BAR);
    }

    FILE *output_file = fopen(output_path, "w");
    if (output_file == NULL) {
        fprintf(stderr, "Error: cannot write the output file %s\n", output_path);
        return 1;
    }

    /* Column names */
    fprintf(output_file, "time_min,depth_m,ambient_pressure_bar");
    for (int i = 0; i < N_COMPARTMENTS; i++) {
        fprintf(output_file, ",p_t%d_bar", i + 1);
    }
    fprintf(output_file, ",p_leading_bar,gf_max,leading_cpt,ceiling_m\n");

    /*
     * Indicators of the whole dive. The supersaturation is always highest
     * during or after the ascent, since the compartments stay undersaturated
     * while the diver goes down and stays at the bottom, so looking for the
     * maximum over the whole dive is enough.
     */
    double highest_gf = -1e30;
    double time_of_highest_gf_min = 0.0;
    double depth_of_highest_gf_m = 0.0;
    int leading_at_highest_gf = 1;
    double highest_ceiling_m = 0.0;
    double time_supersaturated_min = 0.0;

    /*
     * Time loop. The state is written at the start of every step, and one last
     * time at the end of the profile, so the surfacing instant - where the
     * supersaturation is usually highest - appears in the output file.
     */
    for (int step = 0; step <= number_of_steps; step++) {

        double current_time_min = step * TIME_STEP_MIN;
        int segment = segment_at(&dive, current_time_min);
        double depth_of_diver_m = depth_at(&dive, segment, current_time_min);
        double ambient_pressure_bar = SURFACE_PRESSURE_BAR
                                    + BAR_PER_METER * depth_of_diver_m;
        double inspired_bar = inspired_nitrogen(ambient_pressure_bar);

        /* Speed at which the inspired nitrogen pressure changes on this segment */
        double inspired_rate_bar_per_min = NITROGEN_FRACTION * BAR_PER_METER
                                         * depth_rate(&dive, segment);

        /* Supersaturation indicators of the current state */
        double gf_max = -1e30;
        int leading_compartment = 1;
        double tolerated_ambient_bar = 0.0;    /* of the most demanding compartment */

        for (int i = 0; i < N_COMPARTMENTS; i++) {
            double tolerated_bar = m_value(&zhl16c, i, ambient_pressure_bar);
            double gf = (pressure_bar[i] - ambient_pressure_bar)
                      / (tolerated_bar - ambient_pressure_bar);
            if (gf > gf_max) {
                gf_max = gf;
                leading_compartment = i + 1;
            }
            double ambient_i_bar = tolerated_ambient(&zhl16c, i, pressure_bar[i]);
            if (ambient_i_bar > tolerated_ambient_bar) {
                tolerated_ambient_bar = ambient_i_bar;
            }
        }

        double ceiling_m = (tolerated_ambient_bar - SURFACE_PRESSURE_BAR) / BAR_PER_METER;
        if (ceiling_m < 0.0) {
            ceiling_m = 0.0;      /* a direct ascent to the surface is allowed */
        }
        if (gf_max > highest_gf) {
            highest_gf = gf_max;
            time_of_highest_gf_min = current_time_min;
            depth_of_highest_gf_m = depth_of_diver_m;
            leading_at_highest_gf = leading_compartment;
        }
        if (ceiling_m > highest_ceiling_m) {
            highest_ceiling_m = ceiling_m;
        }
        if (gf_max > 0.0) {
            time_supersaturated_min += TIME_STEP_MIN;
        }

        /* One line of the output file */
        fprintf(output_file, "%.6f,%.6f,%.6f",
                current_time_min, depth_of_diver_m, ambient_pressure_bar);
        for (int i = 0; i < N_COMPARTMENTS; i++) {
            fprintf(output_file, ",%.6f", pressure_bar[i]);
        }
        fprintf(output_file, ",%.6f,%.6f,%d,%.6f\n",
                pressure_bar[leading_compartment - 1], gf_max,
                leading_compartment, ceiling_m);

        /* Nitrogen pressure of every compartment at the end of the step */
        if (step < number_of_steps) {
            for (int i = 0; i < N_COMPARTMENTS; i++) {
                pressure_bar[i] = update_compartment(pressure_bar[i], inspired_bar,
                                                     inspired_rate_bar_per_min,
                                                     zhl16c.half_life_min[i],
                                                     TIME_STEP_MIN);
            }
        }
    }
    fclose(output_file);

    /* Indicators of the whole dive, in a one-line file read by the Python layer */
    FILE *summary_file = fopen(summary_path, "w");
    if (summary_file == NULL) {
        fprintf(stderr, "Error: cannot write the summary file %s\n", summary_path);
        return 1;
    }
    fprintf(summary_file,
            "total_time_min,gf_max,t_gf_max_min,depth_at_gf_max_m,leading_cpt,"
            "ceiling_max_m,time_supersat_min\n");
    fprintf(summary_file, "%.4f,%.4f,%.2f,%.2f,%d,%.2f,%.2f\n",
            total_time_min, highest_gf, time_of_highest_gf_min,
            depth_of_highest_gf_m, leading_at_highest_gf,
            highest_ceiling_m, time_supersaturated_min);
    fclose(summary_file);

    printf("profile %s: %.2f min, %d steps, gf_max %.4f, ceiling_max %.2f m\n",
           profile_path, total_time_min, number_of_steps, highest_gf, highest_ceiling_m);

    return 0;
}
