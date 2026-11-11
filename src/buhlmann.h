/*
 * buhlmann.h - Nitrogen uptake and elimination in the 16 tissue compartments
 *              of the Buhlmann ZH-L16C model (air dives).
 *
 * Units used everywhere: pressure in bar, time in minutes, depth in metres.
 */
#ifndef BUHLMANN_H
#define BUHLMANN_H

#define N_CPT 16          /* number of tissue compartments in ZH-L16C */

/* Physical constants */
#define P_SURFACE 1.01325 /* atmospheric pressure at sea level [bar]            */
#define BAR_PER_M 0.1     /* pressure increase per metre of seawater [bar/m]    */
#define P_H2O     0.0627  /* water vapour pressure in the lungs at 37 C [bar]   */
#define F_N2_AIR  0.7902  /* fraction of nitrogen in air [-]                    */

/* Model parameters, one value per compartment (read from data/zhl16c_n2.csv) */
typedef struct {
    double half_time[N_CPT]; /* nitrogen half-time [min]                */
    double a[N_CPT];         /* Buhlmann coefficient a [bar]            */
    double b[N_CPT];         /* Buhlmann coefficient b [-]              */
} Coefficients;

/* State of the diver: nitrogen partial pressure in each compartment [bar] */
typedef struct {
    double p_t[N_CPT];
} Tissues;

/* Reads the coefficient file. Returns 0 on success, -1 on error. */
int load_coefficients(const char *path, Coefficients *c);

/* Ambient (absolute) pressure at a given depth [bar]. */
double ambient_pressure(double depth_m);

/* Nitrogen partial pressure inspired in the lungs at ambient pressure p_amb [bar]. */
double inspired_pn2(double p_amb);

/* Tissues saturated at the surface before the dive. */
void init_tissues_surface(Tissues *t);

/* Haldane equation: constant depth (ambient pressure p_amb) during dt_min. */
void haldane_step(Tissues *t, const Coefficients *c, double p_amb, double dt_min);

/* Schreiner equation: ambient pressure changes linearly from p_amb_start
 * at rate rate_bar_per_min (positive = descent, negative = ascent) during dt_min.
 * With rate = 0 it reduces to the Haldane equation. */
void schreiner_step(Tissues *t, const Coefficients *c, double p_amb_start,
                    double rate_bar_per_min, double dt_min);

/* Buhlmann M-value of compartment i: maximum tolerated tissue pressure
 * at ambient pressure p_amb [bar]. */
double m_value(const Coefficients *c, int i, double p_amb);

/* Gradient factor of compartment i: supersaturation as a fraction of the
 * allowed supersaturation. < 0: undersaturated, 0: equilibrium,
 * 1: M-value reached, > 1: M-value exceeded. */
double gradient_factor(const Coefficients *c, int i, double p_t, double p_amb);

/* Lowest ambient pressure the diver may ascend to without exceeding any
 * M-value [bar] (the "ceiling"). */
double ceiling_pressure(const Coefficients *c, const Tissues *t);

#endif
